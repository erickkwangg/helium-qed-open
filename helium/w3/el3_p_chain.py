#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P, E_L3), run 20 (2026-12-22): many selections of one family's bulk functions from ONE
build. Every number is an **estimate**. Differences of partial rows only: this script forms no E0(K), fits no
row, gives no value or estimate of E_L3 and compares nothing with a published number.

WHY. Run 19 measured each selection of functions with its own partial row of 4 to 13 minutes. But a family that
is a part of a larger one has exact matrices that are principal submatrices of the larger one's, and source
vectors that are sub-vectors. And if the functions are ordered so that the selections are nested (each one the
first n functions of the next), ONE Cholesky factor serves them all: for S = L L^T and M = L^-1 (lower
triangular), the leading n x n block of M is the M of the leading block of S, so the orthonormalized Hamiltonian
of the first n functions is the leading block of M H M^T, and the projections are the first n entries of M v.
One build of the largest family, one Cholesky per ordering (a "chain") and one eigh in doubles per selection
give what el3_p_pl3.build gives for each selection (tested against the stored rows of run 19).

    python helium/w3/el3_p_chain.py superset --family Fo --tmax 10 --out /tmp/Fo_T10.pkl
    python helium/w3/el3_p_chain.py chain /tmp/Fo_T10.pkl --chain T --chain C --chain A:t<=8 --out helium/w3/el3_p_chain_rows/S6_Fo_b55.json
    python helium/w3/el3_p_chain.py table helium/w3/el3_p_chain_rows/S6_Fo_b55.json

THE SUPERSET (`superset`). One family (3D^o or 3F^o; since run 22 also 3P^o and the even families 3S^e, 3P^e,
3D^e, see RUN 22 below): run 18's selection on the rungs (BASE_SPEC; with
`--spectator` one more spectator exponent, to which the rule any:any:1 of the selection applies), bulk sets
at Omega = 3, and every function of the pair `--pair` (default the state's second pair, 5/2 5/2) with
a + b + c <= `--tmax` (el3_p_pl3.families with --bulk-spec FAMILY ALPHA BETA any:any:TMAX; the base's functions
come first). It computes the source vectors of S and t on the steep rule and the exact matrices, as build does,
and writes them to a pickle (large; not stored in git).

A CHAIN (`chain`). 'KEY[:FILTER,...]': the added functions that pass the filters, sorted by KEY, with a cut
after every value of KEY. KEY is one of t (a + b + c), a (the power of electron 1 of the primitive: the f wave
of the kind 111, the d wave of 112 and n1), c (the power of r12), b (the power of electron 2). A filter is
t<=N, a<=N, b<=N, c<=N or kind=NAME. Every cut is a family that `el3_p_pl3.py build --bulk-spec FAMILY ALPHA
BETA RULE` builds with the rule printed beside it, channel:any:T:A:C or, with a cap on electron 2,
channel:any:T:A:C:B (tested: the same functions). `superset --rule` builds the superset itself with such caps.

THE READING of each cut against the base (the family without added functions), as el3_p_explore_run19.py's:
the change of the family's part of kPt(k) on a grid, k_half, the lowest omega, the change of the family's part
of (2/3 pi) PV int_0^K kPt dk at K = 3000 and of a fitted limit with the linear term (LW on G9) and without
(L on M). All of them are differences of two partial rows.

THE GUARD (run 21; NOTES.md 29). High powers of r12 on one exponent pair are nearly dependent. The part of an
error of the source vector along a nearly dependent combination is divided by a small number, and the cut then
shows weight that is not there; the chain's other checks pass on such a cut (run 20). Measured in run 21: the
error that is amplified is the ROUNDING of the sums over the quadrature points (3e-16 of an entry, independent
from entry to entry), not the quadrature rule's own error (1e-11 to 1e-9, but common to the nearly dependent
functions: a quadrature is an exact integral with another measure). Two measures, both from the chain's own
Cholesky factor and spectra:
- `noise` (always, unless --noise-eps 0): the reading recomputed with model errors of the vector, entry i
  changed by eps_i v_i times a standard normal number (el3_p_pl3.noise_vectors; --noise-eps, default
  el3_p_pl3.NOISE_EPS = 5e-16; --noise-draws): the root mean square over the draws of the change of every
  reading, and the mean of the part that is quadratic in the error. With `--noise-eps second` the size of each
  entry's error is the difference between the two supersets' vectors.
- `gap` (with --second SUPERSET: the same functions and state with the vector computed again, at another
  quadrature order or summed in another order, e.g. `superset --chunk 7000 --workers 1 --matrices-from`): the
  change of every reading when the second vector is used in place of the first. No model: a measurement.
A cut is `read` if the noise (and the gap, if there is one) of its fitted limit (LW on G9) is at most READ_SHARE
of the step from the cut before, and every cut before it is read (run 20's criterion, 5 %).

RUN 22: THE OTHER FOUR FAMILIES (NOTES.md 30).
- 3P^o: an odd family like the two above (the vector of S). On an exponent pair its d-wave vector q1 is left out
  wherever the family holds the four plain functions it is a combination of (el3_p_pl3.bulk_selection), and
  that depends on the selection: a cut of a superset that holds q1 functions need not be the family that its
  rule builds. So the superset of 3P^o takes the plain functions only: `superset --family Po --rule 1k:any:T...`
  (required; the cuts' rules then carry the channel 1k). Its lowest pseudostate is the 2^3P state itself, with
  omega within 1e-7 of zero and of either sign (el3_p_pl3.py's docstring, (b)).
- 3S^e, 3P^e, 3D^e: the exact matrices come from pfam.exact_components, and the weights are
  W_n = +(2/10) alpha^u_n alpha^v_n from the TWO source vectors of u and v. They have no sign: a cut may add or
  remove weight, and the closure sum_n alpha^u_n alpha^v_n need not grow. The file stores `closure_uv` and
  `direct_uv` in the place of `closure_SS` and `direct_SS`. The guard changes both vectors: the noise with
  independent draws for u and for v (as check 7 of el3_p_pl3.build), the gap with the second superset's u and v.
  3S^e has one negative omega, the 2^3S state below 2^3P; the low integral is the principal value.
"""
import argparse
import json
import multiprocessing
import pathlib
import pickle
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_p_pl3 as drv  # noqa: E402
import el3_p_explore_run19 as ex  # noqa: E402

KS = ex.KS
RUNGS = ["5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120"]
BASE_SPEC = {"Po": ["any:any:1", "q1k:3/5:4:1:1"], "Do": ["any:any:1", "n1k:3/5:2:1:1"],          # run 18 (NOTES.md 26b)
             "Fo": ["any:any:1", "112k:3/5:4:1:1"], "Se": ["any:any:2", "dk:3/5:5:3:2"],
             "Pe": ["any:any:1", "Ak:3/5:4:1:1"], "De": ["any:any:1", "12k:3/5:4:1:1"]}
KEYS = ("t", "a", "b", "c")
CLOSURE_KEY = {False: "SS", True: "uv"}      # the closure stored with a cut: sum sigma^2 (odd), sum alpha_u alpha_v (even)
READ_SHARE = 0.05      # a cut is read if the noise of its fitted limit is at most this share of its step (NOTES.md 28d)


# ------------------------------------------------------------------------------------------------
# Chains: orderings of the added functions with cuts
# ------------------------------------------------------------------------------------------------
def attributes(entry):
    """entry = (kind, a, b, c, alpha, beta) of one function."""
    kind, a, b, c = entry[:4]
    return {"kind": kind, "a": a, "b": b, "c": c, "t": a + b + c}


def parse_chain(text):
    """'KEY[:FILTER,...]' -> (key, [(name, op, value), ...]); see the docstring."""
    key, _, rest = text.partition(":")
    key = key.lower()
    if key not in KEYS:
        raise ValueError(f"a chain's key is one of {KEYS}, not {key!r}")
    filters = []
    for item in filter(None, rest.split(",")):
        if "<=" in item:
            name, value = item.split("<=")
            if name not in KEYS:
                raise ValueError(f"unknown filter {item!r}")
            filters.append((name, "<=", int(value)))
        elif "=" in item:
            name, value = item.split("=")
            if name != "kind":
                raise ValueError(f"unknown filter {item!r}")
            filters.append((name, "=", value))
        else:
            raise ValueError(f"unknown filter {item!r}")
    return key, filters


def rule_of(key, value, filters, tmax):
    """The --bulk-spec rule channel:any:T:A:C that selects a cut, with a sixth field B if the power of
    electron 2 is capped (el3_p_pl3.parse_rung_rule)."""
    caps = {"t": tmax, "a": None, "b": None, "c": None, "kind": None}
    for name, _, v in filters:
        caps[name] = v if caps[name] is None or name == "kind" else min(caps[name], v)
    caps[key] = value if caps[key] is None else min(caps[key], value)
    channel = "any" if caps["kind"] is None else f"{caps['kind']}k"
    return ":".join([channel, "any", str(caps["t"])] + ["any" if caps[k] is None else str(caps[k]) for k in ("a", "c")]
                    + ([str(caps["b"])] if caps["b"] is not None else []))


def chain_order(basis, n0, text, tmax, caps=()):
    """(order, cuts): the indices of the base's functions followed by the added ones that pass the chain's
    filters, sorted by its key (ties in the stored order), and for each value of the key the cut
    {"value", "N", "rule"}: the first N functions are the family that the rule selects. caps: the filters that
    the superset itself was built with (superset --rule); they enter the rules of the cuts."""
    key, filters = parse_chain(text)
    added = []
    for i in range(n0, len(basis)):
        at = attributes(basis[i])
        if all((at[name] <= v) if op == "<=" else (at[name] == v) for name, op, v in filters):
            added.append((at[key], i))
    added.sort()
    cuts = []
    for value in sorted({v for v, _ in added}):
        cuts.append({"value": value, "N": n0 + sum(1 for w, _ in added if w <= value),
                     "rule": rule_of(key, value, filters + list(caps), tmax)})
    return list(range(n0)) + [i for _, i in added], cuts


# ------------------------------------------------------------------------------------------------
# One Cholesky for a chain
# ------------------------------------------------------------------------------------------------
def tri_index(i, j, n):
    """The place of (i, j) in the upper triangle stored row by row."""
    if i > j:
        i, j = j, i
    return i * n - i * (i - 1) // 2 + (j - i)


def exact_matrix(tri, nfull, order):
    """The fmpq_mat of the functions `order` from the stored upper triangle of (p, q) pairs."""
    import flint
    n = len(order)
    return flint.fmpq_mat(n, n, [flint.fmpq(*tri[tri_index(order[i], order[j], nfull)]) for i in range(n) for j in range(n)])


def chain_spectra(S, H, E, vectors, cuts, prec=512):
    """For each n in `cuts`: (omega, [projections of each vector]) of the first n functions, as
    el2_pl2.spectrum(H[:n, :n], S[:n, :n], E, [v[:n] ...]) gives them, from one Cholesky of the whole S.
    S, H: fmpq_mat (or anything arb_mat takes); E: an arb or a float; returns (results, info)."""
    import flint
    import el2_pl2
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        n = Sa.nrows()
        M = el2_pl2.chol_inverse(Sa)
        # M is lower triangular up to the rounding of arb's inversion in chol_inverse's leaves (1e-150 at 512 bits)
        upper = max((abs(float(M[i, j].mid())) for i in range(n) for j in range(i + 1, n)), default=0.0)
        scale = max(abs(float(M[i, i].mid())) for i in range(n))
        if upper > 2.0 ** (-0.75 * prec) * scale:
            raise ValueError("the inverse Cholesky factor is not lower triangular")
        resid = (M * Sa * M.transpose()).mid()
        ortho = max(abs(float((resid[i, j] - (1 if i == j else 0)).mid())) for i in range(n) for j in range(n))
        Hp = (M * Ha * M.transpose()).mid()
        Hd = np.array([[float(Hp[i, j].mid()) for j in range(n)] for i in range(n)])
        Hd = 0.5 * (Hd + Hd.T)
        mv = []
        for v in vectors:
            col = M * el2_pl2._col(list(v))
            mv.append(np.array([float(col[i, 0].mid()) for i in range(n)]))
        e = float(E.mid()) if hasattr(E, "mid") else float(E)
        out = []
        for k in cuts:
            vals, Y = np.linalg.eigh(Hd[:k, :k])
            out.append((vals - e, [Y.T @ m[:k] for m in mv]))
        return out, {"orthonormality": ortho}
    finally:
        flint.ctx.prec = old


def vector_names(fam):
    """The source vectors whose projections make a family's weights: S (odd), u and v (even)."""
    return ("S",) if fam in drv.ODD else ("u", "v")


def family_part(fam, om, sg):
    """A family's entry of a row, as el3_p_pl3.weights reads it. sg: the projections of S (an odd family), or
    the pair (of u, of v) for an even one."""
    part = {"omegas": [float(x) for x in om]}
    if fam in drv.ODD:
        part["sigma"] = [float(x) for x in sg]
    else:
        part["alpha_u"], part["alpha_v"] = ([float(x) for x in p] for p in sg)
    return part


def plain_closure(fam, sg):
    """sum sigma^2 (odd: the squared norm of the source's projection on the family's functions, which cannot
    fall when functions are added) or sum alpha_u alpha_v (even: no sign)."""
    if fam in drv.ODD:
        return float(np.sum(np.square(sg)))
    return float(np.sum(np.asarray(sg[0]) * np.asarray(sg[1])))


def closure(fam, sg):
    """The family's part of the closure of A_3 from its projections: -(3/10) sum sigma^2 (odd),
    +(2/10) sum alpha_u alpha_v (even)."""
    return (-0.3 if fam in drv.ODD else 0.2) * plain_closure(fam, sg)


def reading(fam, om, sg, om0, sg0):
    """One cut against the base: differences of two partial rows (no E0, no fit of a row, no value). sg, sg0:
    the projections of S for an odd family, the pairs (of u, of v) for an even one."""
    row = {"families": {fam: family_part(fam, om, sg)}}
    base = {"families": {fam: family_part(fam, om0, sg0)}}
    return {"lowest_omega": float(np.min(om)),
            "dkPt": [float(v) for v in ex.family_kpt(row, fam, KS) - ex.family_kpt(base, fam, KS)],
            "dclosure": float((-0.3 if fam in drv.ODD else 0.2) * (plain_closure(fam, sg) - plain_closure(fam, sg0))),
            "k_half": ex.k_half(row, base, fam),
            "dE0_3000": drv.PREF * (drv.low_integral(row, 3000, family=fam) - drv.low_integral(base, 3000, family=fam)),
            "fitted_LW_G9": float(drv.fitted_step(row, base, "LW", "G9", family=fam)),
            "fitted_L_M": float(drv.fitted_step(row, base, "L", "M", family=fam))}


def reading_change(om, sg, dsg, om0, sg0, dsg0, even=False):
    """For each perturbation of the projections (rows of dsg, dsg0: the cut's and the base's), the (linear,
    quadratic) parts of the change of the weights of the cut MINUS the base, on the poles of both: what
    el3_p_pl3.noise_summary and linear_readings take. The readings of a cut against its base are linear in
    these weights (tested against `reading`). even (run 22): sg, sg0 and every perturbation are pairs
    (of u, of v), and the weights are (2/10) alpha_u alpha_v."""
    poles = np.concatenate([np.asarray(om, float), np.asarray(om0, float)])
    changes = []
    for d, d0 in zip(dsg, dsg0):
        if even:
            l, q = drv.weight_changes(sg[0], d[0], sg[1], d[1], factor=0.2)
            l0, q0 = drv.weight_changes(sg0[0], d0[0], sg0[1], d0[1], factor=0.2)
        else:
            (l, q), (l0, q0) = drv.weight_changes(sg, d), drv.weight_changes(sg0, d0)
        changes.append((np.concatenate([l, -l0]), np.concatenate([q, -q0])))
    return poles, changes


def mark_read(cuts, share=READ_SHARE, use=("noise", "gap"), mark=True):
    """Sets cut["read"]: the noise of the fitted limit (LW on G9; and the gap to a second quadrature order, if
    measured) is at most `share` of the step from the cut before (the first cut: of its own change against the
    base), and every cut before it is read. Returns the value of the last cut that is read (None: none).
    use: which of the two measures count; mark=False: only return the value."""
    last, ok, before = None, True, 0.0
    for cut in cuts:
        step = abs(cut["fitted_LW_G9"] - before)
        before = cut["fitted_LW_G9"]
        sizes = ([cut["noise"]["rms"]["fitted_LW_G9"]] if "noise" in cut and "noise" in use else []) \
            + ([abs(cut["gap"]["fitted_LW_G9"])] if "gap" in cut and "gap" in use else [])
        if not sizes:
            if mark:
                cut.pop("read", None)
            continue
        ok = ok and max(sizes) <= share * step
        if mark:
            cut["read"] = bool(ok)
        if ok:
            last = cut["value"]
    return last


_CACHE = {}


def run_chain(text):
    """One chain of the loaded superset: {"chain", "N", "orthonormality", "seconds", "cuts": [...]}."""
    import flint
    cache = _CACHE["cache"]
    fam, n0, nfull = cache["family"], cache["n0"], len(cache["basis"])
    t0 = time.time()
    order, cuts = chain_order(cache["basis"], n0, text, cache["tmax"], [tuple(c) for c in cache.get("caps", ())])
    S = exact_matrix(cache["S"], nfull, order)
    H = exact_matrix(cache["H"], nfull, order)
    names, even = vector_names(fam), fam in drv.EVEN
    m = len(names)
    vs = [np.asarray(cache["vectors"][k], float)[order] for k in names]
    unit = cache["unit"]
    # the guard: model errors of the vector(s), and the vector(s) of a second superset (another quadrature
    # order, or another order of summation). An even family has two vectors, u and v: independent draws for
    # each (the seeds NOISE_SEED and NOISE_SEED + 1, as check 7 of el3_p_pl3.build), and both of the second's.
    second, eps, draws = _CACHE.get("second"), _CACHE.get("noise_eps", 0), _CACHE.get("noise_draws", drv.NOISE_DRAWS)
    delta = None
    if second is not None:
        # the second superset's projections minus the first's, both in the first's unit
        delta = [np.asarray(second["vectors"][k], float)[order] * (second["unit"] / unit) - v for k, v in zip(names, vs)]
    if eps == "second":
        if delta is None:
            raise ValueError("--noise-eps second needs --second")
        noise = [drv.noise_vectors(np.ones_like(v), np.abs(dl), draws, seed=drv.NOISE_SEED + i)
                 for i, (v, dl) in enumerate(zip(vs, delta))]
    else:
        noise = [drv.noise_vectors(v, eps, draws, seed=drv.NOISE_SEED + i) for i, v in enumerate(vs)] if eps else []
    extra = [x for group in noise for x in group] + (delta if delta is not None else [])
    spectra, info = chain_spectra(S, H, flint.arb(cache["E_str"]), vs + extra, [n0] + [c["N"] for c in cuts],
                                  prec=_CACHE.get("prec", 512))

    def split(proj):
        """(the projections of the family's vectors; one perturbation per draw; the second superset's change):
        for an even family each of them is a pair (of u, of v)."""
        p = [x * unit for x in proj]
        groups = [p[m + i * draws:m + (i + 1) * draws] for i in range(m)] if noise else []
        gap = p[len(p) - m:] if delta is not None else None
        if not even:
            return p[0], (groups[0] if noise else []), (gap[0] if gap is not None else None)
        return tuple(p[:m]), (list(zip(*groups)) if noise else []), (tuple(gap) if gap is not None else None)

    om0 = spectra[0][0]
    sg0, d0, g0 = split(spectra[0][1])
    for cut, (om, proj) in zip(cuts, spectra[1:]):
        sg, d, g = split(proj)
        cut.update(reading(fam, om, sg, om0, sg0))
        cut["negative_omegas"] = int(np.sum(om < 0))
        cut["closure_" + CLOSURE_KEY[even]] = plain_closure(fam, sg)
        if noise:
            poles, changes = reading_change(om, sg, d, om0, sg0, d0, even=even)
            cut["noise"] = drv.noise_summary(poles, changes, KS)
        if delta is not None:
            poles, changes = reading_change(om, sg, [g], om0, sg0, [g0], even=even)
            cut["gap"] = drv.linear_readings(poles, changes[0][0] + changes[0][1], KS)
    out = {"chain": text, "N": len(order), "orthonormality": info["orthonormality"], "prec": _CACHE.get("prec", 512),
           "seconds": time.time() - t0,
           "base": {"N": n0, "lowest_omega": float(om0.min()), "negative_omegas": int(np.sum(om0 < 0)),
                    "closure_" + CLOSURE_KEY[even]: plain_closure(fam, sg0)},
           "cuts": cuts}
    if noise:
        out["noise"] = {"eps": eps, "draws": draws, "seed": drv.NOISE_SEED}
    if delta is not None:
        out["second"] = {"order": second["header"]["order"], "points": second["header"]["points"],
                         "norm_check": second["header"]["norm_check"]}
    if noise or delta is not None:
        out["read_to"] = mark_read(cuts)
        out["read_to_by"] = {k: mark_read(cuts, use=(k,), mark=False)
                             for k, on in (("noise", bool(noise)), ("gap", delta is not None)) if on}
    print(f"chain {text}: {len(order)} functions, {len(cuts)} cuts, {out['seconds']:.0f} s", flush=True)
    return out


def chains(args):
    cache = pickle.loads(pathlib.Path(args.cache).read_bytes())
    _CACHE["cache"] = cache
    _CACHE["prec"] = args.prec
    _CACHE["noise_eps"] = "second" if args.noise_eps == "second" else float(args.noise_eps)
    _CACHE["noise_draws"] = args.noise_draws
    _CACHE["second"] = None
    if args.second:
        other = pickle.loads(pathlib.Path(args.second).read_bytes())
        if other["basis"] != cache["basis"] or other["family"] != cache["family"] or other["n0"] != cache["n0"] \
                or other["header"]["omega_s"] != cache["header"]["omega_s"]:
            raise ValueError("--second: that superset holds other functions or another state")
        _CACHE["second"] = {k: other[k] for k in ("vectors", "unit", "header")}
    texts = list(args.chain)
    if args.workers > 1 and len(texts) > 1:
        with multiprocessing.get_context("fork").Pool(min(args.workers, len(texts))) as pool:
            results = pool.map(run_chain, texts, chunksize=1)
    else:
        results = [run_chain(t) for t in texts]
    out = dict(cache["header"])
    out.update({"label": "convergence data (estimates): differences of partial rows; no value of E_L3",
                "driver": "el3_p_chain.py", "family": cache["family"], "pair": cache["pair"], "tmax": cache["tmax"],
                "superset_rule": cache.get("rule", f"any:any:{cache['tmax']}"),
                "base_N": cache["n0"], "superset_N": len(cache["basis"]),
                "direct_" + CLOSURE_KEY[cache["family"] in drv.EVEN]: cache["direct"][CLOSURE_KEY[cache["family"] in drv.EVEN]],
                "ks": [float(k) for k in KS], "superset_seconds": cache["seconds"], "chains": results})
    if args.out:
        path = pathlib.Path(args.out)
        path.parent.mkdir(parents=True, exist_ok=True)
        old = json.loads(path.read_text()) if path.exists() and args.append else None
        if old is not None:
            same = ("family", "pair", "tmax", "base_N", "superset_N", "omega_s", "points", "order")
            if any(old[k] != out[k] for k in same):
                raise ValueError("--append: the stored file is of another superset")
            have = {c["chain"] for c in results}
            out["chains"] = [c for c in old["chains"] if c["chain"] not in have] + results
        path.write_text(json.dumps(out) + "\n")
    return out


# ------------------------------------------------------------------------------------------------
# The superset: one build
# ------------------------------------------------------------------------------------------------
def superset(args):
    import el2_helium as el2
    import el2_pl2
    import el3_p_sym as sym
    from states import solve_state
    fam = args.family
    if fam not in BASE_SPEC:
        raise ValueError(f"superset: the family is one of {', '.join(BASE_SPEC)}")
    t0 = time.time()
    rung_spec = {fam: list(BASE_SPEC[fam])}
    rule_text = args.rule or f"any:any:{args.tmax}"
    channel, spectator, tmax, cap_a, cap_c, cap_b = (drv.parse_rung_rule(rule_text) + (None,))[:6]
    if spectator != "any":
        raise ValueError("superset --rule: the spectator is 'any' (the pair is given by --pair)")
    if fam == "Po" and channel != "1k":
        # a q1 function is left out where the family holds the four plain functions it is a combination of, and
        # that depends on the selection: with q1 on the pair a cut would not be the family that its rule builds
        raise ValueError("superset --family Po: give --rule 1k:any:T[:A[:C[:B]]] (the plain functions only; the docstring)")
    st = solve_state("2^3P", args.omega_s)
    s = float(st.s.mid())
    caps = ([("kind", "=", channel[:-1])] if channel != "any" else []) \
        + [(name, "<=", cap) for name, cap in (("a", cap_a), ("c", cap_c), ("b", cap_b)) if cap is not None]
    args.tmax = tmax
    bulk_spec = {fam: [[args.pair[0], args.pair[1], rule_text]]}
    spectators = drv.SPECTATORS + tuple(args.spectator)
    base = drv.families(args.omega, args.rungs, which=(fam,), rung_spec=rung_spec, spectators=spectators)[fam]
    full = drv.families(args.omega, args.rungs, which=(fam,), rung_spec=rung_spec, spectators=spectators,
                        bulk_spec=bulk_spec)[fam]
    if full[:len(base)] != base:
        raise ValueError("the base's functions do not come first")
    rule = el2.steep_rule(args.order, el2_pl2.steep_radii(list(args.rungs) + ["2"]))
    print(f"2^3P Omega = {args.omega_s} (N = {len(st.basis)}); {fam}: base {len(base)}, superset {len(full)} "
          f"(pair {args.pair[0]}, {args.pair[1]}, rule {rule_text}); order {args.order}, {rule[0].size} points",
          flush=True)
    src = drv.sources(st, {fam: full}, rule, workers=args.workers, chunk=args.chunk)
    norm = src["norm"]
    t1 = time.time()
    print(f"source vectors: {t1 - t0:.0f} s", flush=True)
    n = len(full)
    entries = [(kind, f.a, f.b, f.c, str(f.alpha), str(f.beta)) for kind, f in full]
    c = sym.contraction_of(fam, full)
    if args.matrices_from:
        # the exact matrices do not depend on the state or on the quadrature rule: take them from another
        # superset of the same functions (for the same family at another state or quadrature order)
        other = pickle.loads(pathlib.Path(args.matrices_from).read_bytes())
        if other["basis"] != entries or other["family"] != fam or other["contraction"] != c:
            raise ValueError("--matrices-from: that superset holds other functions")
        tri_S, tri_H = other["S"], other["H"]
    else:
        if fam in drv.EVEN:
            import pfam
            S, T, V, W = pfam.exact_components(drv.PFAM_NAME[fam], full, workers=args.workers)
        else:
            S, T, V, W = sym.exact_components(fam, full, workers=args.workers)
        H = T - drv.Z * V + W
        tri_S = [(int(S[i, j].p), int(S[i, j].q)) for i in range(n) for j in range(i, n)]
        tri_H = [(int(H[i, j].p), int(H[i, j].q)) for i in range(n) for j in range(i, n)]
    t2 = time.time()
    print(f"exact matrices: {t2 - t1:.0f} s" + (" (taken from another superset)" if args.matrices_from else ""), flush=True)
    pairs = ("tt", "tS", "SS", "wd", "wv", "uv", "ud")
    total = {k: src[k] / norm for k in pairs}
    L2 = src["L2"] / norm
    header = {"state": "2^3P", "omega_s": args.omega_s, "N_state": len(st.basis), "E": float(st.energy.mid()), "s": s,
              "omega": args.omega, "rungs": [str(k) for k in args.rungs], "rung_spec": rung_spec,
              "spectators": list(spectators), "order": args.order, "plain_rule": False, "points": int(rule[0].size),
              "norm_check": norm / (3 * drv.TWO_PI2 * s) - 1, "L2": L2, "split_error": src["split_error"], "total": total,
              "moments": sym.constants(*(total[k] for k in ("tt", "tS", "SS", "wd", "wv", "uv")), L2=L2)}
    cache = {"header": header, "family": fam, "pair": list(args.pair), "tmax": args.tmax, "n0": len(base),
             "rule": rule_text, "caps": caps,
             "basis": entries, "S": tri_S, "H": tri_H,
             "vectors": {name: np.asarray(v[fam], float) for name, v in src["vectors"].items() if fam in v},
             "direct": {k: src["direct"][k][fam] / norm
                        for k in (("tt", "tS", "SS") if fam in drv.ODD else ("wd", "wv", "uv", "ud"))},
             "unit": float(np.sqrt(drv.FACTOR[fam] / (drv.TWO_PI2 * c * norm))), "contraction": c,
             "E_str": st.energy.mid().str(120, radius=False),
             "seconds": {"vectors": t1 - t0, "matrices": t2 - t1}}
    pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.out).write_bytes(pickle.dumps(cache, protocol=pickle.HIGHEST_PROTOCOL))
    print(f"total {time.time() - t0:.0f} s; written {args.out}", flush=True)
    return cache


# ------------------------------------------------------------------------------------------------
# The table
# ------------------------------------------------------------------------------------------------
def table(path, out=None):
    d = json.loads(pathlib.Path(path).read_text())
    L = [f"W3: nested selections of the {d['family']} family's functions on the pair ({d['pair'][0]}, {d['pair'][1]}),",
         "from one build (el3_p_chain.py). Estimates; differences of partial rows only: no E0(K), no fit of a row, no",
         "value of E_L3, nothing compared with a published number.",
         f"State 2^3P at Omega = {d['omega_s']} ({d['N_state']} functions); base family {d['base_N']} functions (run 18's selection,",
         f"spectators {', '.join(d['spectators'])}; bulk sets at Omega = {d['omega']}); superset {d['superset_N']} functions (the pair with the rule {d.get('superset_rule', 'any:any:%d' % d['tmax'])}); the family's direct",
         (f"part of <S|S> is {d['direct_SS']:.6f}." if "direct_SS" in d else
          f"part of <u|v> is {d['direct_uv']:.6f} (an even family: the weights (2/10) alpha_u alpha_v have no sign).")
         + f" Build: vectors {d['superset_seconds']['vectors']:.0f} s, matrices {d['superset_seconds']['matrices']:.0f} s.",
         "Columns: the rule of `el3_p_pl3.py build --bulk-spec` that selects the cut; functions added; the change of the",
         "family's part of kPt at k = 100, 1000, 1e5; k_half; the lowest omega; the change of the family's part of",
         "(2/3 pi) PV int_0^K kPt dk at K = 3000; the change of a fitted limit with the linear term (LW on G9) and",
         "without (L on M).", ""]
    for ch in d["chains"]:
        L.append(f"chain {ch['chain']} ({ch['N']} functions; orthonormality {ch['orthonormality']:.0e}; {ch['seconds']:.0f} s)")
        guard = "noise" in ch or "second" in ch
        if "noise" in ch:
            nz = ch["noise"]
            L.append("  guard: `noise` is the root mean square change of the fitted limit (LW on G9) over %d draws of an error of"
                     % nz["draws"])
            L.append("  each entry of the source vector, " + ("of the size of its difference to the second quadrature order"
                                                             if nz["eps"] == "second" else "%.0e of its size" % nz["eps"])
                     + "; `bias` is the mean of the part quadratic in the error.")
        if "second" in ch:
            L.append(f"  guard: `gap` is the change of the fitted limit with a second source vector (quadrature order {ch['second']['order']},"
                     f" {ch['second']['points']} points) in place of the first (order {d['order']}, {d['points']} points).")
        if guard:
            L.append(f"  A cut is read if noise and gap are at most {READ_SHARE:.0%} of its step and every cut before it is read:"
                     f" read to {ch['chain'].partition(':')[0]} = {ch.get('read_to')}"
                     + "".join(f"; by the {k} alone to {v}" for k, v in ch.get("read_to_by", {}).items()) + ".")
        L.append("  %-22s %5s %11s %11s %11s %7s %10s %9s %9s %9s" % ("rule", "added", "dkPt(100)", "dkPt(1e3)", "dkPt(1e5)",
                                                                    "k_half", "lowest om", "dE0(3000)", "LW on G9", "L on M")
                 + ("  %9s %9s %10s %5s" % ("noise", "bias", "gap", "read") if guard else ""))
        for c in ch["cuts"]:
            ks = d["ks"]
            v = [c["dkPt"][ks.index(k)] for k in (100.0, 1000.0, 1e5)]
            L.append("  %-22s %5d %11.3e %11.3e %11.3e %7s %10.6f %+9.4f %+9.4f %+9.3f"
                     % (c["rule"] or f"({ch['chain']} = {c['value']}: no rule)", c["N"] - d["base_N"], v[0], v[1], v[2],
                        "-" if c["k_half"] is None else "%.3g" % c["k_half"], c["lowest_omega"], c["dE0_3000"],
                        c["fitted_LW_G9"], c["fitted_L_M"])
                     + ("  %9s %9s %10s %5s" % ("%.1e" % c["noise"]["rms"]["fitted_LW_G9"] if "noise" in c else "-",
                                                "%+.1e" % c["noise"]["bias"]["fitted_LW_G9"] if "noise" in c else "-",
                                                "%+.1e" % c["gap"]["fitted_LW_G9"] if "gap" in c else "-",
                                                {True: "yes", False: "no", None: "-"}[c.get("read")]) if guard else ""))
        L.append("")
    text = "\n".join(L)
    print(text)
    if out:
        pathlib.Path(out).write_text(text)
    return text


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("superset")
    s.add_argument("--family", default="Fo")
    s.add_argument("--omega-s", type=int, default=6)
    s.add_argument("--omega", type=int, default=3)
    s.add_argument("--rungs", nargs="*", default=RUNGS)
    s.add_argument("--pair", nargs=2, default=["5/2", "5/2"])
    s.add_argument("--tmax", type=int, default=8)
    s.add_argument("--rule", help="the superset's rule on the pair, channel:any:T[:A[:C[:B]]] (default any:any:TMAX)")
    s.add_argument("--spectator", action="append", default=[],
                   help="one more spectator exponent on the base's rungs (as el3_p_pl3.py build --spectator)")
    s.add_argument("--order", type=int, default=8)
    s.add_argument("--chunk", type=int, default=10000)
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--matrices-from", help="a superset pickle of the same functions: its exact matrices are used")
    s.add_argument("--out", required=True)
    c = sub.add_parser("chain")
    c.add_argument("cache")
    c.add_argument("--chain", action="append", required=True)
    c.add_argument("--workers", type=int, default=1)
    c.add_argument("--prec", type=int, default=512, help="bits of the Cholesky factor (build uses 512)")
    c.add_argument("--noise-eps", default=str(drv.NOISE_EPS),
                   help="the guard: the independent error of an entry of the source vector as a part of its size "
                        "(0: no noise estimate; 'second': the size of each entry's difference to --second)")
    c.add_argument("--noise-draws", type=int, default=drv.NOISE_DRAWS)
    c.add_argument("--second", help="the guard: a superset of the same functions and state with the source vector "
                                    "computed again (another quadrature order, or another order of summation); "
                                    "the change of every reading with its vector is stored as `gap`")
    c.add_argument("--append", action="store_true", help="keep the chains already in --out")
    c.add_argument("--out")
    t = sub.add_parser("table")
    t.add_argument("file")
    t.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "superset":
        superset(args)
    elif args.cmd == "chain":
        chains(args)
    else:
        table(args.file, args.out)


if __name__ == "__main__":
    main()
