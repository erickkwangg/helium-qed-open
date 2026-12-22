#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P, E_L3), run 17 (2026-12-22): the response of E_L3 of 2^3P from its six families of
intermediate states. Every number from this file is an **estimate** (double-precision quadrature and
diagonalization). `build` rows are convergence data: this script forms no value of E_L3, no E0(K) and no fit of
a row, and compares nothing with a published number. A later rule (E3P, not written yet) does that from these
rows; it must be pushed before its rows and before any E0(K) of a 2^3P row is looked at, because the lead has
seen the published E_L3 of 2^3P (run 7).

    python helium/w3/el3_p_pl3.py build --omega-s 4 --omega 3 --rungs 5 10 20 40 80 160 --out helium/w3/el3_p_pl3_rows/S4_O3_r160.json
    python helium/w3/el3_p_pl3.py steps BASE.json ROW.json [ROW.json ...]        (whole rows)
    python helium/w3/el3_p_pl3.py famsteps BASE.json ROW.json [ROW.json ...]     (family by family)
    python helium/w3/el3_p_pl3.py merge BASE.json OTHER.json --families Se --out MERGED.json

WHAT IS COMPUTED (el3_pl3.py's docstring for an S state; NOTES.md 13e, 21a, 24b). With the sources t, w, d of
P_L3 (YPP18 = arXiv:1808.00806v3, label `eq:PL3c`) and their commutators S = (H - E) t, u = (H - E) w,
v = (H - E) d, summed over the three Cartesian components of the P state and divided by the summed norm,
    k P_L3(k) = G_3 k^2 + F_3 k + kPt(k),     kPt(k) = (k/10) [3 <S|G|S> - 2 <u|G|v>]  ->  A_3  (k -> oo),
    E_L3 = (2/3 pi) lim_K { PV int_0^K kPt dk - [A_3 K + 2 B_3 sqrt K + (C_3/2) ln^2 K + D_3 ln K] },
with G = 1/(E - H - k); the term -<L^2>/(4k) of P_L3 is the -<L^2>/4 in G_3 and does not enter kPt.

SIX FAMILIES (el3_p_sym.py, tested there by closures; pfam.py; odd_states.py).
- The symmetric source X^ijk = S^ij[psi_k] splits into a vector, a symmetric traceless rank-2 and a symmetric
  traceless rank-3 part (YPP18's identity of label `30`), which go to 3P^o, 3D^o and 3F^o intermediate states:
      <S|G|S> = (20/3) (3P^o) + 6 (3D^o) + (3F^o).
- The vector sources u_i[psi_m], v_i[psi_m] split into trace, antisymmetric and symmetric traceless parts,
  which go to 3S^e, 3P^e and 3D^e:  <u|G|v> = (3S^e) + (3P^e) + (3D^e).
For each family f, with the stored exact matrices S_f, H_f = T - Z V + W (2 pi^2 dropped; the full contraction
is c_f times the stored matrix), pseudostates c_n (c_n^T S_f c_n = 1), omega_n = E_n - E, and the raw
quadrature vectors s_N = sum over components and points of w B_N . source:
    part of <a|G|b> = - F_f sum_n (c_n.a)(c_n.b) / [2 pi^2 c_f N (omega_n + k)],     N = sum_m <psi_m|psi_m>,
F_f = 20/3, 6, 1 for the odd families and 1 for the even ones. A row stores the projections already scaled
by sqrt(F_f/(2 pi^2 c_f N)): `sigma`, `tau` (of S and t; odd families) and `alpha_u`, `alpha_v`, `alpha_w`,
`beta_d` (even families), so that
    kPt(k) = k sum_n W_n/(omega_n + k),      W_n = -(3/10) sigma_n^2  (odd),   +(2/10) alpha^u_n alpha^v_n  (even),
and the closures are plain sums:  G_3 <- -(1/10)[3 sum tau^2 - 2 sum alpha^w beta^d] - <L^2>/4,
F_3 <- (1/10)[3 sum tau sigma - 2 sum alpha^w alpha^v],  A_3 <- -(1/10)[3 sum sigma^2 - 2 sum alpha^u alpha^v].

TWO THINGS THAT AN S STATE DOES NOT HAVE (NOTES.md 24h).
(a) The 2^3S state lies below 2^3P, so the 3S^e family has one negative omega and kPt a pole at k = -omega.
    The energy shift is the principal value (el2_p_pl2.py's docstring): per pseudostate
    PV int_0^K k dk/(omega + k) = K - omega ln|1 + K/omega|.
(b) The 3P^o family contains the reference state itself, a pseudostate with omega near 0. For an exact state
    its weights vanish: <psi|T^i[t]> = 0 and <psi|T^i[S]> = 0. Every row measures it (`reference`): the
    pseudostate with the largest overlap with psi (the vector <B_N|psi> by the same quadrature), its omega, its
    overlap, its weights in <t|t> and <S|S>, and W_ref, its term in kPt. The reading functions keep it by
    default and drop it with drop_reference=True; a rule must say which it uses and bound the difference.

THE FAMILY OF BASIS FUNCTIONS (el3_p_sym.family_basis; one direction per option). Bulk sets on the state's two
exponent pairs with a + b + c <= Omega (`--omega`, or per family `--omega-family Po 4 ...`); for every steep
exponent of `--rungs` and each spectator exponent (3/5 and 2; `--spectator` adds one) the same sets with
a + b + c <= `--rung-omega` (per family: `--rung-omega-family Se 2 ...`); on the 3P^o rungs also the d-wave
vector `q1` of odd_states.py with a + b + c <= `--po-d-omega` (NOTES.md 24i; -1: without it).
Run 18: `--rung-spec FAMILY RULE [RULE ...]` selects the functions on one family's rungs by channel (which
tensor, and which of its electrons is the steep one), spectator exponent, total power, and caps on the powers
of the steep electron and of r12 (`parse_rung_rule`); the row stores the rules as `rung_spec`.
Run 19: `--bulk-spec FAMILY ALPHA BETA RULE [RULE ...]` adds functions on the exponent pair (ALPHA, BETA) to
one family's bulk sets, selected by the same rules with ALPHA in the place of the steep exponent and BETA as the
spectator: a more diffuse pair (`Fo 1/4 2 any:any:3`), or one channel of a bulk pair to a higher power
(`Fo 2 3/5 112k:any:5:any:1`). Functions that the family already holds are not added twice (`bulk_spec`).

BUILT-IN CHECKS OF EVERY ROW (printed, stored)
 0. the quadrature norm against the exact one; <L^2> - 2; the split of the symmetric sources rebuilt;
 1. even families: the vector of d by quadrature against the exact dipole vector (pfam.dipole_vector_exact);
 2. even families: the dipole response J(k) with the quadrature vector in place of the exact one, on the k
    grid; the Thomas-Reiche-Kuhn sum (2 for a complete basis; it uses the exact vector and the exact norm);
 3. the double-precision spectrum against high-precision linear solves at k = 0.1, 100, 1e4: J(k) for the even
    families, s^T [H - E + k]^-1 s with the vector of S for the odd ones;
 4. the closures of G_3, F_3, A_3 against the moments of the same state on the same points (`moments`: direct
    integrals), family by family (`direct` holds each family's own part), and against our rule values
    (`constants()`); the closure of A_3 converges slowly (the weights fall like omega^-3/2);
 5. the identity S = (H - E) t state by state for the lowest pseudostates: sigma_n/(omega_n tau_n),
    alpha^u_n/(omega_n alpha^w_n), alpha^v_n/(omega_n beta^d_n) (1 only for a complete basis and an exact psi);
 6. the reference state inside the 3P^o family, as in (b).
 7. (run 21) the noise of the source vectors: what independent errors of the entries of a quadrature vector,
    NOISE_EPS of each entry times a standard normal number (the rounding of the sums; `--noise-eps`,
    `--noise-draws`; NOTES.md 29), do to the family's part of kPt, of the low integral and of the fitted limits
    (`noise`: the root mean square over the draws, and the mean of the part that is quadratic in the error,
    which is spurious weight of one sign). A family of nearly dependent functions divides such errors by small
    numbers; checks 0 to 6 pass on it. A model, tested against re-summed vectors (29c); not a bound.
"""
import argparse
import json
import math
import multiprocessing
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))

Z = 2
PREF = 2 / (3 * math.pi)
TWO_PI2 = 2 * math.pi**2
ODD = ("Po", "Do", "Fo")
EVEN = ("Se", "Pe", "De")
FACTOR = {"Po": 20.0 / 3.0, "Do": 6.0, "Fo": 1.0, "Se": 1.0, "Pe": 1.0, "De": 1.0}
PFAM_NAME = {"Se": "S", "Pe": "Pe", "De": "D"}            # pfam.py's names of the even families
KGRID = [0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
KCHECK = [0.1, 100.0, 1e4]
BULK = (("3/5", "2"), ("5/2", "5/2"))
SPECTATORS = ("3/5", "2")
GRIDS = {"M": [200, 300, 500, 700, 1000, 1500, 2000], "lo": [150, 200, 300, 500, 700, 1000, 1500],
         "hi": [300, 500, 700, 1000, 1500, 2000, 3000], "G9": [150, 200, 300, 500, 700, 1000, 1500, 2000, 3000]}
FITS = (("L", "M"), ("Q", "M"), ("L", "lo"), ("L", "hi"), ("LW", "G9"), ("QW", "G9"), ("LW", "hi"))


# ------------------------------------------------------------------------------------------------
# The families
# ------------------------------------------------------------------------------------------------
def parse_rung_rule(text):
    """'channel:spectator:T[:A[:C]]' -> (channel, spectator, T, A, C). One rule of a rung selection (run 18):
    on every steep rung, the functions of that channel on that spectator exponent with a + b + c <= T, the
    power of the steep electron <= A and the power of r12 <= C (no cap if left out). 'any' stands for every
    channel or every spectator. A channel is a kind of the family followed by 'k' (the steep exponent sits on
    electron 1 of the primitive) or 's' (on electron 2):
        Po: 1k (steep p, spectator s), 1s (steep s, spectator p), q1k (steep d, spectator p);
        Do: n1k (steep d, spectator p), n1s (steep p, spectator d);
        Fo: 111k (steep f, spectator s), 111s (steep s, spectator f), 112k (steep d, spectator p),
            112s (steep p, spectator d);
        Se: dk;   Pe: Ak;   De: 11k (steep d, spectator s), 11s (steep s, spectator d), 12k (p and p).
    Run 20: a sixth field, 'channel:spectator:T:A:C:B', caps the power of the other electron (the spectator's)
    at B; the result then has six entries. With `--bulk-spec` on the pair (5/2, 5/2) the rule any:any:T:1:any:1
    keeps both electrons' powers at most 1 and lets the power of r12 run to T (NOTES.md 28c)."""
    parts = text.split(":")
    if not 3 <= len(parts) <= 6:
        raise ValueError(f"a rung rule is channel:spectator:T[:A[:C[:B]]], not {text!r}")
    cap = [None if len(parts) <= i or parts[i] in ("", "any") else int(parts[i]) for i in (3, 4, 5)]
    out = (parts[0], parts[1], int(parts[2]), cap[0], cap[1])
    return out if len(parts) < 6 else out + (cap[2],)


def rung_selection(fam, rungs, spectators, rules):
    """The functions of one family on its steep rungs under a selection: a list of (kind, Primitive), in the
    order el3_p_sym.family_basis would give them. A function is kept if one rule admits it. With one rule
    'any:any:T' this is family_basis's set with a + b + c <= T on every rung (tested).
    On the 3P^o rungs a q1 function is left out if the selection holds the four plain functions it is a
    combination of (NOTES.md 25d): for powers (a, b, c) on the pair (kappa, s) these are the kind-1 functions
    (a+2, b, c), (a, b+2, c), (a, b, c+2) on (kappa, s) and (b, a+2, c) on (s, kappa)."""
    import el3_p_sym as sym
    import odd_states as od
    from integrals import to_fmpq
    rules = [parse_rung_rule(r) if isinstance(r, str) else tuple(r) for r in rules]
    rules = [r + (None,) * (6 - len(r)) for r in rules]
    tmax = max(r[2] for r in rules)
    out = []
    for kappa in rungs:
        kap = to_fmpq(str(kappa))
        for other in spectators:
            full = sym.family_basis(fam, tmax, pairs=((str(kappa), other),))
            if fam == "Po":
                full = full + od.odd_set(tmax, str(kappa), other, "q1")
            sp_ = to_fmpq(other)
            kept = []
            for kind, f in full:
                first = f.alpha == kap
                steep, total = (f.a if first else f.b), f.a + f.b + f.c
                other_power = f.b if first else f.a
                channel = kind + ("k" if first else "s")
                for ch, spec, T, A, C, B in rules:
                    if (ch in ("any", channel) and (spec == "any" or to_fmpq(spec) == sp_) and total <= T
                            and (A is None or steep <= A) and (C is None or f.c <= C)
                            and (B is None or other_power <= B)):
                        kept.append((kind, f))
                        break
            if fam == "Po":
                plain = {(f.a, f.b, f.c, f.alpha == kap) for kind, f in kept if kind == "1"}
                kept = [(kind, f) for kind, f in kept
                        if not (kind == "q1" and {(f.a + 2, f.b, f.c, True), (f.a, f.b + 2, f.c, True),
                                                  (f.a, f.b, f.c + 2, True), (f.b, f.a + 2, f.c, False)} <= plain)]
            out += kept
    return out


def bulk_selection(fam, have, alpha, beta, rules):
    """The functions that one item of a bulk selection (run 19) adds to a family that holds `have`:
    rung_selection on the single pair (alpha, beta), alpha in the place of the steep exponent, without the
    functions that are in `have` already (the same kind and primitive). Two more things are left out because
    they would make the family linearly dependent: for an even family the pair must not be a bulk pair in the
    other order (3S^e and 3P^e functions, and the kind 12 of 3D^e, are the same functions in either order of
    the pair, as different primitives), and a q1 function of 3P^o is dropped if the family holds the four plain
    functions it is a combination of (NOTES.md 25d; rung_selection tests this inside one selection only)."""
    from integrals import to_fmpq
    from solver import Primitive
    al, be = to_fmpq(alpha), to_fmpq(beta)
    if fam in EVEN and al != be and any(to_fmpq(p) == be and to_fmpq(q) == al for p, q in BULK):
        raise ValueError(f"{fam}: give the bulk pair as in BULK, ({beta}, {alpha}); the other order holds the same functions")
    have = set(have)
    new = [x for x in rung_selection(fam, [alpha], [beta], rules) if x not in have]
    if fam == "Po":
        plain = {f for kind, f in have | set(new) if kind == "1"}
        new = [(kind, f) for kind, f in new
               if not (kind == "q1" and {Primitive(f.a + 2, f.b, f.c, f.alpha, f.beta), Primitive(f.a, f.b + 2, f.c, f.alpha, f.beta),
                                         Primitive(f.a, f.b, f.c + 2, f.alpha, f.beta),
                                         Primitive(f.b, f.a + 2, f.c, f.beta, f.alpha)} <= plain)]
    return new


def families(omega, rungs, rung_omega=1, po_d_omega=1, omega_family=None, rung_omega_family=None,
             spectators=SPECTATORS, which=ODD + EVEN, rung_spec=None, bulk_spec=None):
    """{family: [(kind, Primitive)]}: el3_p_sym.family_basis for each family, with the options of the
    docstring. po_d_omega = -1 (or None): no d-wave vector on the 3P^o rungs. rung_spec (run 18):
    {family: [rule, ...]}, a selection of the functions on that family's rungs (parse_rung_rule); for such a
    family rung_omega, rung_omega_family and po_d_omega are not used. bulk_spec (run 19):
    {family: [(alpha, beta, rule, ...), ...]}, more functions on bulk exponent pairs, added at the end of the
    family's list (bulk_selection)."""
    import el3_p_sym as sym
    om = dict.fromkeys(which, omega)
    om.update(omega_family or {})
    ro = dict.fromkeys(which, rung_omega)
    ro.update(rung_omega_family or {})
    pd = None if po_d_omega is None or po_d_omega < 0 else po_d_omega
    rung_spec = {fam: rules for fam, rules in (rung_spec or {}).items() if fam in which}
    out = {fam: sym.family_basis(fam, om[fam], BULK, tuple(rungs), ro[fam], spectators=tuple(spectators),
                                 po_d_omega=pd) for fam in which if fam not in rung_spec}
    for fam, rules in rung_spec.items():
        out[fam] = sym.family_basis(fam, om[fam], BULK) + rung_selection(fam, rungs, spectators, rules)
    out = {fam: out[fam] for fam in which}
    if "Po" in out and "Po" not in rung_spec:
        # r1.r2 = (r1^2 + r2^2 - r12^2)/2, so the d-wave vector q1 times a primitive of total power n is a
        # combination of plain 3P^o functions of total power n + 2 on the same exponent pair: with plain rungs to
        # rung Omega, the q1 functions of total power <= rung Omega - 2 are linearly dependent on them (found in
        # run 17: an exactly singular overlap matrix) and are left out.
        out["Po"] = [(k, f) for k, f in out["Po"] if not (k == "q1" and f.a + f.b + f.c <= ro["Po"] - 2)]
    for fam, items in (bulk_spec or {}).items():
        for alpha, beta, *rules in (items if fam in out else ()):
            out[fam] = out[fam] + bulk_selection(fam, out[fam], alpha, beta, rules)
    return out


# ------------------------------------------------------------------------------------------------
# The source vectors on several cores (el3_p_sym.source_rows on slices of the rule)
# ------------------------------------------------------------------------------------------------
_SRC = {}


def _src_worker(span):
    import el3_p_sym as sym
    lo, hi = span
    rule = tuple(a[lo:hi] for a in _SRC["rule"])
    return sym.source_rows(_SRC["state"], _SRC["bases"], chunk=_SRC["chunk"], rule=rule)


def _add(a, b):
    """Sum two results of source_rows (every entry is additive except split_error, a maximum)."""
    out = {}
    for key, va in a.items():
        vb = b[key]
        if key == "split_error":
            out[key] = max(va, vb)
        elif isinstance(va, dict):
            out[key] = _add(va, vb)
        else:
            out[key] = va + vb
    return out


def sources(state, bases, rule, workers=1, chunk=10000):
    """el3_p_sym.source_rows over the whole rule, in 4 * workers slices on `workers` processes."""
    import el3_p_sym as sym
    rule = tuple(rule[:4])
    n = rule[0].size
    if workers <= 1:
        return sym.source_rows(state, bases, chunk=chunk, rule=rule)
    _SRC.update(state=state, bases=bases, rule=rule, chunk=chunk)
    edges = np.linspace(0, n, 4 * workers + 1).astype(int)
    try:
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_src_worker, [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])], chunksize=1)
    finally:
        _SRC.clear()
    total = parts[0]
    for p in parts[1:]:
        total = _add(total, p)
    return total


# ------------------------------------------------------------------------------------------------
# One row
# ------------------------------------------------------------------------------------------------
def build(args):
    import el2_helium as el2
    import el2_pl2
    import el3_p_sym as sym
    import el3_pl3
    import pfam
    import quadrature as qd
    from states import solve_state
    t0 = time.time()
    st = solve_state("2^3P", args.omega_s)
    s = float(st.s.mid())
    omega_family = dict(zip(args.omega_family[::2], map(int, args.omega_family[1::2])))
    rung_omega_family = dict(zip(args.rung_omega_family[::2], map(int, args.rung_omega_family[1::2])))
    spectators = SPECTATORS + tuple(args.spectator)
    which = tuple(args.families) if args.families else ODD + EVEN
    noise_eps, noise_draws = getattr(args, "noise_eps", NOISE_EPS), getattr(args, "noise_draws", NOISE_DRAWS)
    rung_spec = {item[0]: list(item[1:]) for item in (getattr(args, "rung_spec", None) or [])}
    bulk_spec = {}
    for item in (getattr(args, "bulk_spec", None) or []):
        if len(item) < 4:
            raise ValueError("--bulk-spec takes FAMILY ALPHA BETA RULE [RULE ...]")
        bulk_spec.setdefault(item[0], []).append(list(item[1:]))
    bases = families(args.omega, args.rungs, args.rung_omega, args.po_d_omega, omega_family, rung_omega_family,
                     spectators, which, rung_spec, bulk_spec)
    if args.plain or not args.rungs:
        rule = qd.symmetric_rule(args.order)[:4]
    else:
        rule = el2.steep_rule(args.order, el2_pl2.steep_radii(list(args.rungs) + ["2"]))
    print(f"2^3P Omega = {args.omega_s} (N = {len(st.basis)}); families "
          + ", ".join(f"{fam} {len(b)}" for fam, b in bases.items())
          + f"; order {args.order}, {rule[0].size} points ({'plain' if args.plain or not args.rungs else 'steep'} rule)",
          flush=True)
    src = sources(st, bases, rule, workers=args.workers, chunk=args.chunk)
    norm = src["norm"]
    t1 = time.time()
    print(f"source vectors: {t1 - t0:.0f} s", flush=True)
    pairs = ("tt", "tS", "SS", "wd", "wv", "uv", "ud")
    total = {k: src[k] / norm for k in pairs}
    L2 = src["L2"] / norm
    row = {"label": "convergence data (estimates); no value of E_L3", "driver": "el3_p_pl3.py",
           "state": "2^3P", "omega_s": args.omega_s, "N_state": len(st.basis), "E": float(st.energy.mid()), "s": s,
           "omega": args.omega, "rungs": [str(k) for k in args.rungs], "rung_omega": args.rung_omega,
           "po_d_omega": args.po_d_omega, "omega_family": omega_family, "rung_omega_family": rung_omega_family,
           "rung_spec": {fam: rules for fam, rules in rung_spec.items() if fam in which},
           "bulk_spec": {fam: items for fam, items in bulk_spec.items() if fam in which},
           "spectators": list(spectators), "order": args.order, "plain_rule": bool(args.plain or not args.rungs),
           "points": int(rule[0].size), "norm_check": norm / (3 * TWO_PI2 * s) - 1, "L2": L2,
           "split_error": src["split_error"], "total": total,
           "moments": sym.constants(*(total[k] for k in ("tt", "tS", "SS", "wd", "wv", "uv")), L2=L2),
           "kcheck": KCHECK, "check3_prec": args.check3_prec, "seconds": {"vectors": t1 - t0}, "families": {}}
    ks = np.array(KGRID)
    trk = 0.0
    for fam, basis in bases.items():
        t2 = time.time()
        if fam in EVEN:
            S, T, V, W = pfam.exact_components(PFAM_NAME[fam], basis, workers=args.workers)
        else:
            S, T, V, W = sym.exact_components(fam, basis, workers=args.workers)
        H = T - Z * V + W
        c = sym.contraction_of(fam, basis)
        unit = math.sqrt(FACTOR[fam] / (TWO_PI2 * c * norm))
        t3 = time.time()
        vec = {name: v[fam] for name, v in src["vectors"].items() if fam in v}
        part = {"N": len(basis), "contraction": c}
        if fam in ODD:
            names = ["S", "t"] + (["psi"] if fam == "Po" else [])
            draws = noise_vectors(vec["S"], noise_eps, noise_draws) if noise_eps else []
            om, proj, info = el2_pl2.spectrum(H, S, st.energy, [list(vec[k]) for k in names] + [list(x) for x in draws])
            sg, ta = proj[0] * unit, proj[1] * unit
            if draws:
                part["noise"] = noise_summary(om, [weight_changes(sg, x * unit) for x in proj[len(names):]])
            if args.check3_prec:
                direct = el3_pl3.direct_form(H, S, st.energy, vec["S"], KCHECK, prec=args.check3_prec)
                spec = [float(np.sum(proj[0]**2 / (om + k))) for k in KCHECK]
                part["check3_spectrum_minus_solve_relative"] = [a / b - 1 for a, b in zip(spec, direct)]
            part.update({"direct": {k: src["direct"][k][fam] / norm for k in ("tt", "tS", "SS")},
                         "closure": {"tt": float(np.sum(ta**2)), "tS": float(np.sum(ta * sg)), "SS": float(np.sum(sg**2))},
                         "sigma": [float(x) for x in sg], "tau": [float(x) for x in ta]})
            n5 = min(6, om.size)
            part["check5_sigma_over_omega_tau"] = [float(sg[i] / (om[i] * ta[i])) if ta[i] != 0 else None for i in range(n5)]
            if fam == "Po":
                ov = proj[2]**2 / (TWO_PI2 * c * norm)           # the weight of psi in each pseudostate; sums to 1
                i0 = int(np.argmax(ov))
                part["reference"] = {"index": i0, "omega": float(om[i0]), "overlap": float(ov[i0]),
                                     "closure_psi": float(np.sum(ov)), "weight_tt": float(ta[i0]**2),
                                     "weight_SS": float(sg[i0]**2), "W": float(-0.3 * sg[i0]**2)}
        else:
            bx = pfam.dipole_vector_exact(basis, st)
            bxf = np.array([float(v.mid()) for v in bx])
            dq = vec["d"] / TWO_PI2
            draws = (noise_vectors(vec["u"], noise_eps, noise_draws)
                     + noise_vectors(vec["v"], noise_eps, noise_draws, seed=NOISE_SEED + 1)) if noise_eps else []
            om, proj, info = el2_pl2.spectrum(H, S, st.energy, [list(vec["u"]), list(vec["v"]), list(vec["w"]),
                                                               list(vec["d"]), bx, list(dq)] + [list(x) for x in draws])
            au, av, aw, bd = (p * unit for p in proj[:4])
            if draws:
                nd = len(draws) // 2
                part["noise"] = noise_summary(om, [weight_changes(au, proj[6 + i] * unit, av, proj[6 + nd + i] * unit, factor=0.2)
                                                   for i in range(nd)])
            be, bq = proj[4], proj[5]
            jq = np.sum(bq**2 / (om + ks[:, None]), axis=1) / np.sum(be**2 / (om + ks[:, None]), axis=1) - 1
            part.update({"check1_d_quadrature_error": float(np.max(np.abs(dq - bxf)) / np.max(np.abs(bxf))),
                         "check2_J_quadrature_d_relative": float(np.max(np.abs(jq))),
                         "trk": (2 / 3) * float(np.sum(be**2 / om)) / (3 * s * c)})
            trk += part["trk"]
            if args.check3_prec:
                j_direct = el2_pl2.direct_j(H, S, st.energy, bx, KCHECK, st.s, prec=args.check3_prec)
                j_spec = [float(3 * np.sum(be**2 / (om + k)) / s) for k in KCHECK]
                part["check3_spectrum_minus_solve_relative"] = [a / b - 1 for a, b in zip(j_spec, j_direct)]
            part.update({"direct": {k: src["direct"][k][fam] / norm for k in ("wd", "wv", "uv", "ud")},
                         "closure": {"wd": float(np.sum(aw * bd)), "wv": float(np.sum(aw * av)),
                                     "uv": float(np.sum(au * av)), "ud": float(np.sum(au * bd))},
                         "alpha_u": [float(x) for x in au], "alpha_v": [float(x) for x in av],
                         "alpha_w": [float(x) for x in aw], "beta_d": [float(x) for x in bd]})
            n5 = min(6, om.size)
            part["check5_alpha_u_over_omega_alpha_w"] = [float(au[i] / (om[i] * aw[i])) for i in range(n5)]
            part["check5_alpha_v_over_omega_beta_d"] = [float(av[i] / (om[i] * bd[i])) for i in range(n5)]
        t4 = time.time()
        part.update({"omegas": [float(x) for x in om], "lowest_omega": float(om.min()), "highest_omega": float(om.max()),
                     "negative_omegas": int(np.sum(om < 0)), "orthonormality": info["orthonormality"],
                     "seconds": {"matrices": t3 - t2, "spectrum_and_checks": t4 - t3}})
        row["families"][fam] = part
        c3 = part.get("check3_spectrum_minus_solve_relative")
        key = "SS" if fam in ODD else "uv"
        print(f"{fam}: N = {part['N']}, omega from {part['lowest_omega']:+.6f} to {part['highest_omega']:.3e} "
              f"({part['negative_omegas']} negative); check 3 {'not run' if c3 is None else '%.1e' % max(abs(v) for v in c3)}"
              + (f"; check 1 {part['check1_d_quadrature_error']:.1e}, check 2 {part['check2_J_quadrature_d_relative']:.1e}"
                 if fam in EVEN else "")
              + f"; closure of {key} {part['closure'][key]:.5f} of {part['direct'][key]:.5f}; seconds "
              f"{t3 - t2:.0f} + {t4 - t3:.0f}", flush=True)
        if "noise" in part:
            part["noise"].update({"eps": noise_eps, "seed": NOISE_SEED})
            nz = part["noise"]["rms"]
            print(f"   check 7, the noise of the source vectors (eps {noise_eps:.0e}, {noise_draws} draws): kPt "
                  f"{max(nz['kPt']):.1e}, low integral at K = 3000 {nz['E0_3000']:.1e}, fitted limit (LW on G9) "
                  f"{nz['fitted_LW_G9']:.1e}" + ("   <-- ABOVE %.0e: nearly dependent functions" % NOISE_WARN
                                               if nz["fitted_LW_G9"] > NOISE_WARN else ""), flush=True)
    if set(row["families"]) == set(ODD + EVEN):
        row["trk"] = trk
        row["closure"] = closures(row)
        row["kgrid"], row["kPt"] = KGRID, [float(x) for x in kpt(row, KGRID)]
        ref = row["families"]["Po"]["reference"]
        print(f"norm check {row['norm_check']:.1e}; <L^2> - 2 = {L2 - 2:.1e}; Thomas-Reiche-Kuhn {trk:.8f} (2)")
        print("closures against the moments of the same state:  "
              + ";  ".join(f"{k} {row['closure'][k]:.6f} of {row['moments'][k]:.6f}" for k in ("G3", "F3", "A3")))
        print(f"reference state in 3P^o: pseudostate {ref['index']} at omega = {ref['omega']:+.3e}, overlap "
              f"{ref['overlap']:.9f}, weight in <t|t> {ref['weight_tt']:.1e}, in <S|S> {ref['weight_SS']:.1e}, "
              f"W_ref = {ref['W']:.1e}")
    row["seconds"]["total"] = time.time() - t0
    print(f"total {row['seconds']['total']:.0f} s", flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")
    return row


# ------------------------------------------------------------------------------------------------
# Reading a stored row
# ------------------------------------------------------------------------------------------------
def _arr(part, *keys):
    return (np.array(part[k], float) for k in keys)


def weights(row, drop_reference=False, family=None):
    """(omega_n, W_n) over the six families: kPt(k) = k sum_n W_n/(omega_n + k). drop_reference: without the
    pseudostate of the 3P^o family that is the reference state itself (docstring, (b)). family: the terms of
    that one family only (the response is a sum over the families, so a change of one family's basis changes
    only its own terms)."""
    om, W = [], []
    for fam, part in row["families"].items():
        if family is not None and fam != family:
            continue
        o = np.array(part["omegas"], float)
        if fam in ODD:
            (sg,) = _arr(part, "sigma")
            w = -0.3 * sg**2
            if fam == "Po" and drop_reference:
                w[part["reference"]["index"]] = 0.0
        else:
            au, av = _arr(part, "alpha_u", "alpha_v")
            w = 0.2 * au * av
        om.append(o)
        W.append(w)
    return np.concatenate(om), np.concatenate(W)


def kpt(row, ks, drop_reference=False):
    """kPt(k) of a stored row (not at a pole k = -omega of the 3S^e family)."""
    om, W = weights(row, drop_reference)
    ks = np.atleast_1d(np.asarray(ks, float))
    return ks * np.sum(W / (om + ks[:, None]), axis=1)


def pv_kernel(om, K):
    """PV int_0^K k dk/(omega + k) = K - omega ln|1 + K/omega| for either sign of omega; K at omega = 0."""
    import el2_p_pl2
    om = np.asarray(om, float)
    tiny = np.abs(om) < 1e-200
    return np.where(tiny, K, el2_p_pl2.pv_kernel(np.where(tiny, 1.0, om), K))


def low_integral(row, K, drop_reference=False, family=None):
    """The principal value of int_0^K kPt dk of a stored row, in closed form (of one family's terms if named)."""
    om, W = weights(row, drop_reference, family)
    return float(np.sum(W * pv_kernel(om, K)))


def closures(row):
    """Check 4: G_3, F_3, A_3 from the six families' sums, with the row's own <L^2>."""
    f = row["families"]
    tt, tS, SS = (sum(f[k]["closure"][name] for k in ODD) for name in ("tt", "tS", "SS"))
    wd, wv, uv = (sum(f[k]["closure"][name] for k in EVEN) for name in ("wd", "wv", "uv"))
    return {"G3": -(3 * tt - 2 * wd) / 10 - row["L2"] / 4, "F3": (3 * tS - 2 * wv) / 10, "A3": -(3 * SS - 2 * uv) / 10}


def direct_kpt(row, ks):
    """Check 5, second form: (k^3/10)[3 <t|G|t> - 2 <w|G|d>] minus its own k^2 and k terms, from the same row;
    it equals kPt only if sigma_n = omega_n tau_n state by state, and it loses digits as k grows."""
    ks = np.atleast_1d(np.asarray(ks, float))
    full = np.zeros_like(ks)
    g, f = 0.0, 0.0
    for fam, part in row["families"].items():
        o = np.array(part["omegas"], float)
        if fam in ODD:
            sg, ta = _arr(part, "sigma", "tau")
            full += ks**3 * np.sum(-0.3 * ta**2 / (o + ks[:, None]), axis=1)
            g += -0.3 * float(np.sum(ta**2))
            f += 0.3 * float(np.sum(ta * sg))
        else:
            aw, bd, av = _arr(part, "alpha_w", "beta_d", "alpha_v")
            full += ks**3 * np.sum(0.2 * aw * bd / (o + ks[:, None]), axis=1)
            g += 0.2 * float(np.sum(aw * bd))
            f += -0.2 * float(np.sum(aw * av))
    return full - g * ks**2 - f * ks


def constants():
    """(c, cu): our large-k constants of P_L3 for 2^3P and their u: A_3 of rule A3P (run 13), B_3, C_3, D_3 of
    rule D3 (run 5), G_3 of rule G3P (run 12), F_3 of rule F3 (run 2)."""
    a3 = json.loads((HERE / "el3_a3_23P.json").read_text())["rule"]
    d3 = json.loads((HERE / "el3_d3_23P.json").read_text())
    g3 = json.loads((HERE / "el2_a2_g3_23P.json").read_text())["rules"]["G3"]
    f3 = json.loads((HERE / "el3_f3.json").read_text())["2^3P"]["F3"]
    c = {"A3": a3["value"], "B3": d3["B3"]["value"], "C3": d3["C3"]["value"], "D3": d3["D3"]["value"],
         "G3": g3["value"], "F3": f3["value"]}
    cu = {"A3": a3["u"], "B3": d3["B3"]["u"], "C3": d3["C3"]["u"], "D3": d3["D3"]["u"], "G3": g3["u"], "F3": f3["u"]}
    return c, cu


def asymptote(c, ks):
    """A_3 + B_3/sqrt(k) + C_3 ln k/k + D_3/k: the large-k form of kPt (NOTES.md section 3)."""
    ks = np.atleast_1d(np.asarray(ks, float))
    return c["A3"] + c["B3"] / np.sqrt(ks) + c["C3"] * np.log(ks) / ks + c["D3"] / ks


def remainder(row, ks, c=None):
    """kPt(k) minus its large-k form with our constants: a pointwise diagnostic of the high-energy end of a
    row (it falls like k^-3/2 where the basis follows the response). Not an E0(K) and not a fit."""
    c = c or constants()[0]
    return kpt(row, ks) - asymptote(c, ks)


def checks(row):
    """The largest of each built-in check over the families, and the reference state's numbers."""
    fam = row["families"]
    c3 = [p.get("check3_spectrum_minus_solve_relative") for p in fam.values()]
    out = {"norm": abs(row["norm_check"]), "L2": abs(row["L2"] - 2), "split": row["split_error"],
           "check1": max((fam[k]["check1_d_quadrature_error"] for k in EVEN if k in fam), default=None),
           "check2": max((fam[k]["check2_J_quadrature_d_relative"] for k in EVEN if k in fam), default=None),
           "check3": None if any(v is None for v in c3) else max(abs(x) for v in c3 for x in v),
           "orthonormality": max(p["orthonormality"] for p in fam.values()),
           "negative_omegas": {k: p["negative_omegas"] for k, p in fam.items()},
           # check 7 (rows from run 21 on): the largest noise over the families, and the sum of their noises of
           # the fitted limit (linear: the families' errors are not independent of each other by any test)
           "noise_kPt": None if any("noise" not in p for p in fam.values())
           else max(max(p["noise"]["rms"]["kPt"]) for p in fam.values()),
           "noise_fitted_LW_G9": None if any("noise" not in p for p in fam.values())
           else sum(p["noise"]["rms"]["fitted_LW_G9"] for p in fam.values())}
    if "trk" in row:
        out["trk"] = row["trk"]
    if "Po" in fam:
        out["reference"] = {k: fam["Po"]["reference"][k] for k in ("omega", "overlap", "weight_SS", "W")}
    return out


# ------------------------------------------------------------------------------------------------
# Check 7 (run 21): the noise of the source vectors in a family of nearly dependent functions
# ------------------------------------------------------------------------------------------------
NOISE_EPS = 5e-16      # the size of the INDEPENDENT part of the error of one entry of a source vector, as a part
#                        of the entry: the rounding of the sums over the quadrature points. Measured in run 21
#                        (NOTES.md 29c): one rule summed in two orders gives entries that differ by 2 to 5e-16
#                        (median), and independent errors of that size reproduce the change of the readings. The
#                        rule's own error is a million times larger (1e-11 to 1e-9 between orders 8 and 10) but
#                        it is common to nearly dependent functions and is not amplified (29b): do not put it here.
NOISE_DRAWS = 8
NOISE_SEED = 21
NOISE_WARN = 1e-4      # build prints a warning if the noise of a family's fitted limit (LW on G9) is above this


def noise_vectors(v, eps=NOISE_EPS, draws=NOISE_DRAWS, seed=NOISE_SEED):
    """`draws` model errors of the quadrature vector v: entry i is |eps_i v_i| times a standard normal number
    (eps: one number, or one per entry). A model, not a bound: independent errors, as the rounding of the sums
    gives them (two summations of one rule differ by about NOISE_EPS). The same seed gives the same draws."""
    rng = np.random.default_rng(seed)
    v = np.asarray(v, float)
    size = np.abs(np.broadcast_to(np.asarray(eps, float), v.shape) * v)
    return [size * rng.standard_normal(v.size) for _ in range(draws)]


def linear_readings(om, W, ks=None):
    """The readings that are linear in the weights W_n of poles at omega_n, kPt(k) = k sum_n W_n/(omega_n + k):
    kPt on the grid ks (KGRID), the closure sum_n W_n, (2/3 pi) PV int_0^K kPt dk at K = 3000 and the fitted
    limits of that integral (LW on G9, L on M; a least-squares fit is linear in its data). Meant for CHANGES of
    weights (a perturbed vector minus the vector itself, a cut minus its base): no E0(K) and no value."""
    import el2_p_pl2
    om, W = np.asarray(om, float), np.asarray(W, float)
    ks = np.array(KGRID if ks is None else ks, float)
    low = {K: PREF * float(np.sum(W * pv_kernel(om, K))) for K in sorted(set(GRIDS["G9"]) | set(GRIDS["M"]) | {3000})}
    return {"kPt": [float(x) for x in ks * np.sum(W / (om + ks[:, None]), axis=1)], "closure": float(np.sum(W)),
            "E0_3000": low[3000],
            "fitted_LW_G9": el2_p_pl2.fit(GRIDS["G9"], [low[K] for K in GRIDS["G9"]], "LW")[0],
            "fitted_L_M": el2_p_pl2.fit(GRIDS["M"], [low[K] for K in GRIDS["M"]], "L")[0]}


def weight_changes(a, da, b=None, db=None, factor=-0.3):
    """(linear part, quadratic part) of the change of the weights factor * a_n b_n when the projections a, b
    change by da, db. Odd families: W = -(3/10) sigma^2 (b = a, the default); even: W = (2/10) alpha_u alpha_v."""
    a, da = np.asarray(a, float), np.asarray(da, float)
    if b is None:
        return 2 * factor * a * da, factor * da**2
    b, db = np.asarray(b, float), np.asarray(db, float)
    return factor * (a * db + da * b), factor * da * db


def noise_summary(om, changes, ks=None):
    """changes: for each draw the (linear part, quadratic part) of the change of the weights at the poles om.
    -> {"draws", "rms": the root mean square over the draws of each linear reading of the whole change,
        "bias": the mean over the draws of the readings of the quadratic part alone (for an odd family it is
        spurious weight of one sign), "largest": the largest |reading| of the whole change over the draws}."""
    lin = [linear_readings(om, a, ks) for a, _ in changes]
    quad = [linear_readings(om, b, ks) for _, b in changes]
    out = {"draws": len(changes), "rms": {}, "bias": {}, "largest": {}}
    for key, sample in lin[0].items():
        tot = np.array([np.atleast_1d(l[key]) + np.atleast_1d(q[key]) for l, q in zip(lin, quad)])
        qd = np.array([np.atleast_1d(q[key]) for q in quad])
        vals = {"rms": np.sqrt(np.mean(tot**2, axis=0)), "bias": np.mean(qd, axis=0), "largest": np.max(np.abs(tot), axis=0)}
        for name, x in vals.items():
            out[name][key] = [float(t) for t in x] if isinstance(sample, list) else float(x[0])
    return out


# ------------------------------------------------------------------------------------------------
# Steps between rows (differences only; no value)
# ------------------------------------------------------------------------------------------------
def step(row, base, Ks=(100, 300, 1000, 2000, 3000)):
    """What a change of basis does: the change of kPt on the grid and of (2/3 pi) PV int_0^K kPt dk
    (alpha^7 m; the change of E0(K) for one state and one set of constants). No value of E_L3."""
    ks = np.array(KGRID)
    return {"kPt": [float(v) for v in (kpt(row, ks) - kpt(base, ks))],
            "E0": {K: PREF * (low_integral(row, K) - low_integral(base, K)) for K in Ks}}


def fitted_step(row, base, form="LW", grid="G9", family=None):
    """The change of a fitted limit between two rows of one state: the fit of the DIFFERENCE of their low
    integrals (a least-squares fit is linear in its data; el2_p_pl2.fit's forms). No E0 and no value.
    family: the part of the change that comes from that family's terms."""
    import el2_p_pl2
    Ks = np.array(GRIDS[grid], float)
    y = np.array([PREF * (low_integral(row, K, family=family) - low_integral(base, K, family=family)) for K in Ks])
    return el2_p_pl2.fit(Ks, y, form)[0]


def family_steps(row, base, Ks=(300, 1000, 3000), fits=(("LW", "G9"), ("L", "M")), other_rule=False,
                 other_state=False):
    """Per family whose basis differs between the two rows (one state, one rule): the change of its part of
    (2/3 pi) PV int_0^K kPt dk and of the fitted limits. One row may enlarge different directions in different
    families; the families do not mix, so each family's step is that of its own direction.
    other_rule: allow rows on different quadrature rules (a longer ladder brings its own break points; then
    every family is listed, and the step holds the change of the rule as well).
    other_state (run 18): allow rows that differ in the 2^3P state; then every family that both rows hold is
    listed, and its step is the state's step on that family's basis (or both changes at once)."""
    if not other_state and row["omega_s"] != base["omega_s"]:
        raise ValueError("the two rows differ in the state")
    if not other_rule and (row["points"], row["order"]) != (base["points"], base["order"]):
        raise ValueError("the two rows differ in the quadrature rule")
    out = {}
    for fam in row["families"]:
        if fam not in base["families"]:
            continue
        a, b = row["families"][fam], base["families"][fam]
        if a["N"] == b["N"] and a["omegas"] == b["omegas"]:
            continue
        out[fam] = {"N": [b["N"], a["N"]],
                    "E0": {K: PREF * (low_integral(row, K, family=fam) - low_integral(base, K, family=fam)) for K in Ks},
                    "fitted": {f"{form} on {grid}": fitted_step(row, base, form, grid, family=fam) for form, grid in fits},
                    "closure_A3_part": [_a3_part(b, fam), _a3_part(a, fam)]}
    return out


def merge(base, other, fams):
    """A row with the families `fams` taken from `other` and everything else from `base`. The response is a sum
    over the families, each from its own basis and matrices, so this is the row a build with those bases would
    give; both rows must have the state and the quadrature rule in common. The closures, the Thomas-Reiche-Kuhn
    sum and kPt on the grid are formed again; `merged_from` records what was taken."""
    same = ("omega_s", "N_state", "points", "order", "plain_rule")
    if any(base[k] != other[k] for k in same):
        raise ValueError("the two rows differ in the state or in the quadrature rule")
    row = {k: v for k, v in base.items() if k != "families"}
    got = dict(base["families"])
    got.update({fam: other["families"][fam] for fam in fams})
    row["families"] = {fam: got[fam] for fam in ODD + EVEN if fam in got}
    row["merged_from"] = dict(base.get("merged_from", {}), **{fam: {"N": other["families"][fam]["N"]} for fam in fams})
    if set(row["families"]) == set(ODD + EVEN):     # either row may be a partial one (build --families ...)
        row["trk"] = sum(row["families"][fam]["trk"] for fam in EVEN)
        row["closure"] = closures(row)
        row["kgrid"], row["kPt"] = KGRID, [float(x) for x in kpt(row, KGRID)]
    return row


def _a3_part(part, fam):
    """A family's part of the closure of A_3, as a fraction of its direct part (1 for a complete basis)."""
    key = "SS" if fam in ODD else "uv"
    return part["closure"][key] / part["direct"][key]


def family_steps_table(base_file, files, out=None, other_rule=False, other_state=False):
    base = json.loads(pathlib.Path(base_file).read_text())
    bname = pathlib.Path(base_file).stem
    L = ["W3: steps of the response of E_L3 of 2^3P, family by family (el3_p_pl3.py famsteps). Convergence data,",
         "estimates: differences of rows only; no value of E_L3, no E0(K), no fit of a row, nothing compared with a",
         "published number. Columns: functions before -> after; the family's share of its part of the closure of A_3",
         "before -> after; the change of its part of (2/3 pi) PV int_0^K kPt dk at K = 300, 1000, 3000 (alpha^7 m);",
         "the change of a fitted limit with the linear term (LW on G9) and without (L on M).", "",
         f"base {bname}: {describe(base)}"]
    result = {}
    for f in files:
        r = json.loads(pathlib.Path(f).read_text())
        name = pathlib.Path(f).stem
        L += ["", f"{name}: {describe(r)}"]
        result[name] = family_steps(r, base, other_rule=other_rule, other_state=other_state)
        for fam, v in result[name].items():
            L.append(f"   {fam}: {v['N'][0]:4d} -> {v['N'][1]:4d};  {v['closure_A3_part'][0]:.4f} -> {v['closure_A3_part'][1]:.4f};  "
                     + "  ".join("%+9.5f" % x for x in v["E0"].values())
                     + ";  " + "  ".join("%+9.5f" % x for x in v["fitted"].values()))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        with open(out, "a") as fh:
            fh.write(text + "\n")
    return result


def describe(r):
    fam = r["families"]
    return (f"state Omega = {r['omega_s']}, bulk Omega = {r['omega']}"
            + (f" (by family {r['omega_family']})" if r.get("omega_family") else "")
            + (f", rungs {r['rungs'][0]} to {r['rungs'][-1]} ({len(r['rungs'])}) at rung Omega = {r['rung_omega']}"
               if r["rungs"] else ", no rungs")
            + (f" (by family {r['rung_omega_family']})" if r.get("rung_omega_family") else "")
            + (f", rung selection {r['rung_spec']}" if r.get("rung_spec") else "")
            + (f", bulk selection {r['bulk_spec']}" if r.get("bulk_spec") else "")
            + f", q1 on the 3P^o rungs to {r['po_d_omega']}"
            + (f", spectators {r['spectators']}" if list(r["spectators"]) != list(SPECTATORS) else "")
            + f", order {r['order']}; N = " + " + ".join(f"{fam[k]['N']}" for k in fam)
            + (f"; families {[k for k in r['merged_from'] if k != 'files']} merged in from another row" if r.get("merged_from") else ""))


def steps_table(base_file, files, out=None):
    Ks = (100, 300, 1000, 2000, 3000)
    base = json.loads(pathlib.Path(base_file).read_text())
    bname = pathlib.Path(base_file).stem
    rows = [(pathlib.Path(f).stem, json.loads(pathlib.Path(f).read_text())) for f in files]
    L = ["W3: steps of kPt(k) of 2^3P (the response of E_L3) between stored rows (el3_p_pl3.py steps).",
         "Convergence data, estimates: differences of rows only; no value of E_L3, no E0(K), no fit of a row,",
         "nothing compared with a published number.", ""]
    for name, r in [(bname, base)] + rows:
        ch = checks(r)
        L.append(f"{name}: {describe(r)}")
        L.append(f"   norm {ch['norm']:.1e}; checks 1, 2, 3: {ch['check1']:.1e}, {ch['check2']:.1e}, "
                 + ("not run" if ch["check3"] is None else f"{ch['check3']:.1e}")
                 + f"; Thomas-Reiche-Kuhn {r['trk']:.8f}; closures G3 {r['closure']['G3']:.6f}, F3 {r['closure']['F3']:.5f}, "
                 f"A3 {r['closure']['A3']:.4f} (moments {r['moments']['G3']:.6f}, {r['moments']['F3']:.5f}, {r['moments']['A3']:.4f})")
        ref = ch["reference"]
        L.append(f"   reference state in 3P^o: omega {ref['omega']:+.2e}, overlap {ref['overlap']:.9f}, W_ref {ref['W']:.1e} "
                 f"((2/3 pi) W_ref K at K = 3000: {PREF * ref['W'] * 3000:.1e})")
    L += ["", f"change of kPt(k) from {bname}", "%-28s" % "row" + "".join("%11g" % k for k in KGRID)]
    st = {name: step(r, base, Ks) for name, r in rows}
    for name, _ in rows:
        L.append("%-28s" % name + "".join("%11.2e" % v for v in st[name]["kPt"]))
    L += ["", f"change of (2/3 pi) PV int_0^K kPt dk from {bname} (alpha^7 m)", "%-28s" % "row" + "".join("%11g" % K for K in Ks)]
    for name, _ in rows:
        L.append("%-28s" % name + "".join("%+11.5f" % st[name]["E0"][K] for K in Ks))
    L += ["", f"change of a fitted limit from {bname} (alpha^7 m): the fit of the difference of the two rows' low integrals",
          "%-28s" % "row" + "".join("%11s" % f"{form} on {grid}" for form, grid in FITS)]
    for name, r in rows:
        st[name]["fitted"] = {f"{form} on {grid}": fitted_step(r, base, form, grid) for form, grid in FITS}
        L.append("%-28s" % name + "".join("%+11.5f" % v for v in st[name]["fitted"].values()))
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
    b.add_argument("--omega-s", type=int, default=4, help="Omega of the 2^3P state")
    b.add_argument("--omega", type=int, default=3, help="Omega of the bulk sets")
    b.add_argument("--omega-family", nargs="*", default=[], help="pairs: family Omega, e.g. Po 4 Se 4")
    b.add_argument("--rungs", nargs="*", default=["5", "10", "20", "40", "80", "160"])
    b.add_argument("--rung-omega", type=int, default=1)
    b.add_argument("--rung-omega-family", nargs="*", default=[], help="pairs: family Omega of its rungs, e.g. Se 2")
    b.add_argument("--po-d-omega", type=int, default=1, help="the d-wave vector q1 on the 3P^o rungs (-1: none)")
    b.add_argument("--spectator", action="append", default=[], help="one more spectator exponent on the rungs")
    b.add_argument("--rung-spec", action="append", nargs="+", default=[], metavar="FAMILY_OR_RULE",
                   help="a selection on one family's rungs: the family, then rules channel:spectator:T[:A[:C]] "
                        "(parse_rung_rule), e.g. --rung-spec Do any:any:1 n1k:3/5:4:1:1")
    b.add_argument("--bulk-spec", action="append", nargs="+", default=[], metavar="FAMILY_PAIR_OR_RULE",
                   help="more functions on a bulk exponent pair of one family: FAMILY ALPHA BETA, then rules as for "
                        "--rung-spec with ALPHA as the steep exponent, e.g. --bulk-spec Fo 1/4 2 any:any:3")
    b.add_argument("--families", nargs="*", help="only these families (a partial row: no closures, no kPt)")
    b.add_argument("--order", type=int, default=8)
    b.add_argument("--plain", action="store_true", help="quadrature.symmetric_rule, as el3_p_sym.py's rows")
    b.add_argument("--chunk", type=int, default=10000)
    b.add_argument("--workers", type=int, default=2)
    b.add_argument("--check3-prec", type=int, default=512, help="bits of the solves of check 3 (0: skip it)")
    b.add_argument("--noise-eps", type=float, default=NOISE_EPS,
                   help="check 7: the accuracy of an entry of a source vector as a part of its size (0: skip it)")
    b.add_argument("--noise-draws", type=int, default=NOISE_DRAWS, help="check 7: the number of random draws")
    b.add_argument("--out")
    for name in ("steps", "famsteps"):
        t = sub.add_parser(name)
        t.add_argument("base")
        t.add_argument("files", nargs="+")
        t.add_argument("--out", help="append the table to this file")
        t.add_argument("--other-rule", action="store_true", help="famsteps: rows on different quadrature rules")
        t.add_argument("--other-state", action="store_true", help="famsteps: rows that differ in the 2^3P state")
    m = sub.add_parser("merge", help="a row with some families taken from another row of the same state and rule")
    m.add_argument("base")
    m.add_argument("other")
    m.add_argument("--families", nargs="+", required=True)
    m.add_argument("--out", required=True)
    args = ap.parse_args()
    if args.cmd == "build":
        build(args)
    elif args.cmd == "merge":
        row = merge(json.loads(pathlib.Path(args.base).read_text()), json.loads(pathlib.Path(args.other).read_text()),
                    tuple(args.families))
        row["merged_from"]["files"] = [pathlib.Path(args.base).name, pathlib.Path(args.other).name]
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")
        print(f"{args.out}: {describe(row)}; families {args.families} from {args.other}")
    elif args.cmd == "steps":
        steps_table(args.base, args.files, args.out)
    else:
        family_steps_table(args.base, args.files, args.out, other_rule=args.other_rule, other_state=args.other_state)


if __name__ == "__main__":
    main()
