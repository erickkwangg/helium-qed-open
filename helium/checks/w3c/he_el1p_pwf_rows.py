"""W3c run 118: the row driver for P_pwf's part of rule HE2P-E1's draft (E_L1 of helium 2³P; NOTES.md sections 128 to
134), A DRAFT. Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or a
published value. No value of E_L1, no QED number.

NOT THE RULE, AND NO ROW OF THE RULE. Rule HE2P-E1 is fixed only when a blind run pushes its full text and code (Phi's
omega, the bases, the u terms, the guards) before any row of its bases (section 128). No basis of the rule is named
here: `build` takes chan_for's channels by (omega_ch, ladder, extra), and the only bases this file runs itself are
`smoke`'s (the first few functions of omega 2 bases) and `sep`'s (chan_for's r2xa channels at omega_ch 2 and 3, the
exploratory separation test of section 134), neither of which is a basis of the rule.

What it does (section 133's split route, he_el1p_pwf.py, unchanged): one channel build (he_el1p_pwf.channel: the three
channel bases, H and S, in 3S the 2³S state), then for each Phi of a list he_el1p_pwf.phi and attach (Phi and delta psi,
their sources on the channels, the 3S pole data), the record's header (he_el1p_pwf.rows's fields before its rows: E2,
<Q>, T_Q(0)'s closed form, A1's parts, k0, the residues, the basis limits), and the rows at the nodes. At each node the
three solves (3S's shifted matrix on b_perp, 3Pe's and 3De's on b) serve all three parts (B and A, delta psi's two
forms, and Q). The node solves, independent of each other, run in worker processes forked after the header (the
matrices shared copy-on-write, as in he_el1p_rows.py). Each header field and each node's full row is made by exactly the
operations of he_el1p_pwf.rows, so the record equals rows's to every digit (`smoke`; tests/test_w3c_el1p_pwf_rows.py).
Each row also carries the smooth row of each part u, T_u minus its 2³S pole residue_u/(k0 - k), summed in the same
order without the pole term (he_el1p.py's convention: alpha'_u = residue_u, beta'_u = 0).

Nodes, by panel: he_el1p_rows.nodes (P0, P1, P2, G(12)'s 12 nodes each in increasing k; X, he_2p_ver_lnk.KS's 16).

Guards, at nodes named by panel and index:
    (a) at index 6 of each G(12) panel (k about 0.210, 13.34, 1 334): the plain ball solve of every channel's full
        row (no split of the 2³S pole; he_el1p_pwf.rows's check (a)) minus the split's full row, per part;
    (e) at P2's last node (k about 9 584.3): the split's rows by ball solves minus the record's (approximate) rows,
        per part, and the largest radius.

Output: <OUT_DIR>/<NAME>_phi<omega_Phi>[_<PANELS>].json, one file per Phi of a build; `merge NAME OMEGA_PHI` as in
he_el1p_rows.py (headers equal to every digit, nodes covered once).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_pwf_rows.py build NAME OMEGA_CH LADDER EXTRA WORKERS OMEGAS_PHI [PANELS]
      python helium/checks/w3c/he_el1p_pwf_rows.py merge NAME OMEGA_PHI
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_pwf_rows.py smoke [WORKERS]
          (the tiny omega 2 bases of he_el1p_pwf.tiny_bases, Phi(2) and Phi(3), all four panels: the driver's records
          against he_el1p_pwf.rows, digit for digit; merged panel files against a one-file record; output
          he_el1p_pwf_rows_smoke_output.txt; files under /tmp)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_pwf_rows.py sep OMEGA_CH OMEGAS_PHI [WORKERS]
          (section 134's separation test: chan_for's r2xa channels at OMEGA_CH, Phi(omega) for each of OMEGAS_PHI, the
          36 G(12) nodes; files in he_el1p_pwf_sep/, named sep_ch<OMEGA_CH>_r2xa)
      python helium/checks/w3c/he_el1p_pwf_rows.py sep_read
          (the separation table through the draft estimator; output he_el1p_pwf_sep_output.txt)
      python helium/checks/w3c/he_el1p_pwf_rows.py extra_read
          (run 118 after the push: the extra step, omega_ch 2 with extra 1 (files in he_el1p_pwf_sep_extra/, made by
          build(..., out_dir=SEP_EXTRA) with Phi(6) and Phi(7)) against extra 0; output he_el1p_pwf_sep_extra_output.txt)
"""
import json
import multiprocessing as mpc
import os
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_el1p_pwf as F  # noqa: E402
import he_el1p_rows as R  # noqa: E402

OUT = os.path.join(HERE, "he_el1p_pwf_rows")
SEP = os.path.join(HERE, "he_el1p_pwf_sep")
PARTS = tuple(F.SGN)            # B, A, Q (he_el1p_pwf.SGN's order, he_2p_pwf.rows's)
HEADER = ("omega", "omega_ch", "ladder", "extra", "others", "dpsi", "N_dpsi", "channels", "E2", "<Q>", "T_Q(0) closed",
          "A1 direct", "k0", "residue", "limit")
GUARD_A = R.GUARD_A

_W = {}


def flags(panel, i, n_in_panel):
    f = ""
    if panel in ("P0", "P1", "P2") and i == GUARD_A:
        f += "a"
    if panel == "P2" and i == n_in_panel - 1:
        f += "e"
    return f


def jobs(panels):
    ns = R.nodes(panels)
    count = {p: sum(1 for q, _, _ in ns if q == p) for p in panels}
    return [(p, i, k, flags(p, i, count[p])) for p, i, k in ns]


def header(ch, ph, at):
    """he_el1p_pwf.rows's fields before its rows, by its operations."""
    pw, dp, C, ea = F._pw()
    chan = ch["chan"]
    out = {"omega": ph["omega_phi"], "omega_ch": ch["omega_ch"], "ladder": ch["ladder"], "extra": ch["extra"],
           "others": list(C.chan_for.__defaults__[2]), "dpsi": ph["dpsi"], "N_dpsi": len(ph["fb"]),
           "channels": {L: len(b) for L, b in chan.items()},
           "E2": {k: dp.fmt(r["E2"], 16) for k, r in ph["sol"].items()}, "<Q>": mp.nstr(at["qav"], 20),
           "T_Q(0) closed": mp.nstr(at["closed"], 20), "A1 direct": {k: mp.nstr(v, 16) for k, v in at["a1"].items()}}
    old = flint.ctx.prec
    flint.ctx.prec = ch["prec"]
    try:
        out["k0"] = at["k0"].mid().str(20, radius=False)
        out["residue"] = {k: v.mid().str(16, radius=False) for k, v in at["resid"].items()}
        out["limit"] = {k: v.mid().str(16, radius=False) for k, v in at["lim"].items()}
    finally:
        flint.ctx.prec = old
    return out


def _parts(e, C, E, k, src, perp, resid, WS, N, k0, ball=False):
    """The node's full rows (he_el1p_pwf.rows's operations and order) and smooth rows (the same sum without the pole
    term). ball: certified solves instead of approximate ones."""
    alg = {} if ball else {"algorithm": "approx"}
    d = e["S"]
    M = d["H"] - (E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
    y = M.solve(d["bperp"], **alg)
    row, sm = {}, {}
    for k_ in SGN_ORDER:
        sv = - 2 * SGN[k_] * WS * (perp[k_].transpose() * y)[0, 0] / N
        row[k_] = resid[k_] / (k0 - k) + sv
        sm[k_] = sv
    for L in ("Pe", "De"):
        f = e[L]
        y = (f["H"] - (E - k) * f["S"]).solve(f["b"], **alg)
        for k_ in SGN_ORDER:
            t = - 2 * SGN[k_] * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
            row[k_] += t
            sm[k_] += t
    return row, sm


SGN = F.SGN
SGN_ORDER = PARTS


def _row(job):
    """One node's rows and its guards; runs in a worker with _W set before the fork."""
    panel, i, kstr, fl = job
    pw, dp, C, ea = F._pw()
    w = _W
    t0 = time.time()
    old = flint.ctx.prec
    flint.ctx.prec = w["prec"]
    try:
        e, N, E, k0, src, perp, resid, WS = (w["at"][x] for x in ("e", "N", "E", "k0", "src", "perp", "resid", "WS"))
        k = flint.arb(kstr)
        row, sm = _parts(e, C, E, k, src, perp, resid, WS, N, k0)
        entry = {"panel": panel, "i": i, "k": kstr, **{k_: v.mid().str(20, radius=False) for k_, v in row.items()},
                 **{f"{k_} smooth": v.mid().str(20, radius=False) for k_, v in sm.items()}}
        if "a" in fl:           # he_el1p_pwf.rows's check (a): every channel by plain ball solves, no split
            plain = {k_: flint.arb(0) for k_ in SGN_ORDER}
            for L in w["chan"]:
                f = e[L]
                y = (f["H"] - (E - k) * f["S"]).solve(f["b"])
                for k_ in SGN_ORDER:
                    plain[k_] += -2 * SGN[k_] * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
            entry["(a)"] = {k_: (row[k_] - plain[k_]).mid().str(3, radius=False) for k_ in SGN_ORDER}
        if "e" in fl:
            try:
                cert, _ = _parts(e, C, E, k, src, perp, resid, WS, N, k0, ball=True)
                entry["(e)"] = {k_: (cert[k_] - row[k_]).mid().str(5, radius=False) for k_ in SGN_ORDER}
                entry["(e) radius"] = max((cert[k_].rad() for k_ in SGN_ORDER), key=float).str(5, radius=False)
            except (ValueError, ZeroDivisionError) as exc:     # a ball solve could not certify its matrix
                entry["(e)"] = f"failed: {exc}"
    finally:
        flint.ctx.prec = old
    entry["seconds"] = round(time.time() - t0, 2)
    return entry


def run_rows(ch, ph, panels=R.DEFAULT_PANELS, workers=1, at=None):
    """The record of Phi on this channel build: attach, header, then the rows (workers forked after the header)."""
    t0 = time.time()
    at = F.attach(ch, ph, workers) if at is None else at
    out = header(ch, ph, at)
    out["seconds channel"], out["seconds phi"], out["seconds attach"] = ch["seconds"], ph["seconds"], at["seconds"]
    _W.clear()
    _W.update(at=at, prec=ch["prec"], chan=list(ch["chan"]))
    js = jobs(panels)
    if workers > 1:
        with mpc.get_context("fork").Pool(workers) as pool:
            rows = pool.map(_row, js, chunksize=1)
    else:
        rows = [_row(j) for j in js]
    out["panels"] = list(panels)
    out["rows"] = rows
    out["workers"] = workers
    out["seconds rows"] = round(time.time() - t0, 1)
    return out


def build(name, omega_ch, ladder, extra, workers, omegas_phi, panels=R.DEFAULT_PANELS, out_dir=OUT, bases=None,
          phis=None):
    """One channel build, then one record per Phi, each written as it is made. Returns {omega_Phi: record}. phis:
    {omega_Phi: he_el1p_pwf.phi's result} to reuse (the tests)."""
    import he_2p_pwf_gap as gap_mod
    gap_mod.install()       # the dense ladders (r2xa and others) of he_2p_pwf_gap.EXTRA
    t0 = time.time()
    ch = F.channel(omega_ch, ladder, extra, bases=bases)
    print(f"  {name}: channels omega_ch {omega_ch} {ladder} extra{extra}: "
          f"{ {L: d['n'] for L, d in ch['data'].items()} }, built in {ch['seconds']} s", flush=True)
    made = {}
    for om in omegas_phi:
        ph = phis[om] if phis and om in phis else F.phi(om, workers=workers)
        rec = run_rows(ch, ph, panels, workers)
        rec = {"rule": "HE2P-E1 (draft; NOTES.md sections 128 to 134)", "name": name,
               "made_by": f"he_el1p_pwf_rows.py build {name} {omega_ch} {ladder} {extra} {workers} {om} "
                          f"{','.join(panels)} (W3c)", **rec}
        rec["seconds total"] = round(time.time() - t0, 1)
        R.write(rec, os.path.join(out_dir, R.fname(name, om, panels)))
        made[om] = rec
        slow = max(rec["rows"], key=lambda r: r["seconds"])
        print(f"  {name} Phi({om}): k0 {rec['k0']}, limit {rec['limit']}; {len(rec['rows'])} rows on {workers} "
              f"workers in {rec['seconds rows']} s (slowest node {slow['seconds']} s); Phi {ph['seconds']} s, "
              f"attach {rec['seconds attach']} s", flush=True)
    return made


def merge(name, omega_phi, out_dir=OUT):
    """Join the panel files of NAME at Phi(omega_Phi) into one record (he_el1p_rows.merge's checks)."""
    pre, whole = f"{name}_phi{omega_phi}_", f"{name}_phi{omega_phi}.json"
    parts = [json.load(open(os.path.join(out_dir, f), encoding="utf-8")) for f in sorted(os.listdir(out_dir))
             if f.startswith(pre) and f.endswith(".json")]
    if not parts:
        raise SystemExit(f"no panel files {pre}*.json in {out_dir}")
    for p in parts[1:]:
        for f in HEADER:
            if p[f] != parts[0][f]:
                raise SystemExit(f"{f} differs between panel files: {p[f]} and {parts[0][f]}")
    panels = [q for p in parts for q in p["panels"]]
    if len(set(panels)) != len(panels):
        raise SystemExit(f"a panel is in two files: {panels}")
    order = [q for q in R.PANELS if q in panels]
    want = R.nodes(order)
    got = [(r["panel"], r["i"], r["k"]) for p in parts for r in p["rows"]]
    if sorted(got) != sorted(want):
        raise SystemExit("the rows do not cover the panels' nodes once")
    byk = {(r["panel"], r["i"]): r for p in parts for r in p["rows"]}
    out = {f: parts[0][f] for f in ("rule", "name") + HEADER}
    out["panels"] = order
    out["parts"] = [p["made_by"] for p in parts]
    out["rows"] = [byk[(q, i)] for q, i, _ in want]
    R.write(out, os.path.join(out_dir, whole))
    return out


def same(rec, ref):
    """The fields he_el1p_pwf.rows makes, compared digit for digit: [(field, equal)]."""
    res = [(f, rec[f] == ref[f]) for f in F.FIELDS if f != "rows"]
    byk = {r["k"]: r for r in rec["rows"]}
    mine = [{k: v for k, v in byk[r["k"]].items() if k in r} for r in ref["rows"]]
    res.append(("rows", mine == ref["rows"]))
    return res


def smoke(workers=2):
    """The driver on he_el1p_pwf's tiny bases (never the rule's) against he_el1p_pwf.rows, and its times."""
    import he_2p_pwf_gap as gap_mod
    gap_mod.install()
    lines = [f"he_el1p_pwf_rows.py smoke (W3c run 118): the driver's records against he_el1p_pwf.rows, {workers} "
             "workers, panels P0, P1, P2, X (52 nodes); bases: he_el1p_pwf.tiny_bases (the first 12, 8 and 8 functions "
             "of chan_for's omega 2 bases on r4), never a basis of the rule; files under /tmp. Estimates; no value of "
             "E_L1."]
    tmp = tempfile.mkdtemp(prefix="he_el1p_pwf_rows_smoke_")
    whole_dir, panel_dir = os.path.join(tmp, "whole"), os.path.join(tmp, "panels")
    bases = F.tiny_bases(2, "r4")
    made = build("smoke", 2, "r4", 0, workers, (2, 3), R.PANELS, out_dir=whole_dir, bases=bases)
    ch = F.channel(2, "r4", bases=bases)
    ks = [k for _, _, k in R.nodes(R.PANELS)]
    a_ks = [r["k"] for r in made[2]["rows"] if "(a)" in r]
    ok = True
    for om, rec in made.items():
        ph = F.phi(om)
        t = time.time()
        ref = F.rows(ch, ph, ks, check_k=a_ks[0])
        ts = time.time() - t
        res = same(rec, ref)
        sm_ok = True
        with mp.workdps(30):        # smooth rows: full minus residue/(k0 - k), to the strings' 16 to 20 digits
            k0 = mp.mpf(rec["k0"])
            for r in rec["rows"]:
                k = mp.mpf(r["k"])
                for u in PARTS:
                    diff = mp.mpf(r[u]) - mp.mpf(rec["residue"][u]) / (k0 - k) - mp.mpf(r[f"{u} smooth"])
                    sm_ok &= abs(diff) <= mp.mpf("1e-14") * (1 + abs(mp.mpf(rec["residue"][u]) / (k0 - k)))
        ok &= all(e for _, e in res) and sm_ok
        g = {key: [(r["panel"], r["i"], r[key]) for r in rec["rows"] if key in r]
             for key in ("(a)", "(e)", "(e) radius")}
        lines.append(f"Phi({om}): every field equal: {all(e for _, e in res)} {[f for f, e in res if not e] or ''}; "
                     f"smooth rows = full - residue/(k0 - k) to the strings' digits: {sm_ok}; driver rows "
                     f"{rec['seconds rows']} s on {workers} workers, he_el1p_pwf.rows {ts:.1f} s in one; guards (a) "
                     f"{g['(a)']}, (e) {g['(e)']}, (e) radius {g['(e) radius']}")
    for pan in (("P0",), ("P1", "P2", "X")):
        build("smoke", 2, "r4", 0, workers, (2,), pan, out_dir=panel_dir, bases=bases)
    m = merge("smoke", 2, out_dir=panel_dir)
    whole = made[2]
    eq = R._timeless(m["rows"]) == R._timeless(whole["rows"]) and all(m[f] == whole[f] for f in HEADER)
    ok &= eq
    lines.append(f"merge of the panel files P0 and P1,P2,X equals the one-file record: {eq}")
    lines.append(f"all equal: {ok}")
    print("\n".join(lines))
    return ok, lines


# --- section 134: the separation test on chan_for's r2xa channels at omega_ch 2 and 3 (exploratory; not the rule) ---

SEP_LADDER = "r2xa"


def sep(omega_ch, omegas_phi, workers=2):
    return build(f"sep_ch{omega_ch}_{SEP_LADDER}", omega_ch, SEP_LADDER, 0, workers, omegas_phi, R.DEFAULT_PANELS,
                 out_dir=SEP)


def lin(rec, u):
    """The draft estimator (he_el1p.estimate: G(12), EFGHI+d on (300, 1e4), K = 1e4, every constant 0) on part u's rows
    Y = k T_u (full) and k (T_u - residue_u/(k0 - k)) (smooth), with the pole's Q_pole at the record's own k0 (alpha' =
    residue_u, beta' = 0). Linear in the rows: a step a -> b at fixed Phi is lin(b) - lin(a), an I1 value; alone it is
    not one (Phi's constants A1 to D1 are not subtracted). Returns (I1, Q_pole)."""
    import he_el1p as e1
    mp.mp.dps = 40
    W = e1.grid()
    zero = {n: mp.mpf(0) for n in ("A1", "B1", "C1", "D1")}
    rows_ = {}
    for r in rec["rows"]:
        if r["k"] in W:
            k = mp.mpf(r["k"])
            rows_[r["k"]] = (k * mp.mpf(r[u]), k * mp.mpf(r[f"{u} smooth"]))
    out = e1.estimate(rows_, zero, poles=[(mp.mpf(rec["residue"][u]), mp.mpf(0), mp.mpf(rec["k0"]))])
    return out["I1"], out["Q_pole"]


def sep_records(path=SEP):
    out = {}
    if not os.path.isdir(path):
        return out
    for f in sorted(os.listdir(path)):
        if f.endswith(".json") and f.startswith("sep_ch"):
            r = json.load(open(os.path.join(path, f), encoding="utf-8"))
            out[(r["omega"], r["omega_ch"])] = r
    return out


def sep_read(path=SEP):
    """The separation table: per part, the basis step omega_ch 2 -> 3 at fixed Phi, the Phi steps on each channel build
    and their difference b - a (the cross term), all through `lin`."""
    recs = sep_records(path)
    oms = sorted({om for om, _ in recs})
    chs = sorted({c for _, c in recs})
    lines = [f"he_el1p_pwf_rows.py sep_read (W3c run 118): P_pwf's rows with Phi(omega_Phi) on chan_for's {SEP_LADDER} "
             f"channels at omega_ch {chs} (exploratory; never a basis of the rule), through the draft estimator "
             "(he_el1p.estimate, every constant 0, each part's 2³S pole in closed form at its record's k0). Parts: B "
             "and A (delta psi's two forms of T_A), Q (T_Q), and B + Q. Estimates; no value of E_L1.",
             "channels: " + "; ".join(f"omega_ch {c}: {next(r['channels'] for (o, cc), r in recs.items() if cc == c)}"
                                      for c in chs)]
    with mp.workdps(40):
        L = {key: {u: lin(r, u) for u in PARTS} for key, r in recs.items()}
        for key in L:
            L[key]["B+Q"] = (L[key]["B"][0] + L[key]["Q"][0], L[key]["B"][1] + L[key]["Q"][1])
        for u in PARTS + ("B+Q",):
            lines.append(f"part {u}: lin I1 (constants 0) per (omega_Phi, omega_ch):")
            for om in oms:
                lines.append(f"  Phi({om}): " + "; ".join(
                    f"omega_ch {c}: {mp.nstr(L[(om, c)][u][0], 10)} (Q_pole {mp.nstr(L[(om, c)][u][1], 6)})"
                    for c in chs if (om, c) in L))
            if len(chs) > 1:
                a, b = chs[0], chs[-1]
                both = [om for om in oms if (om, a) in L and (om, b) in L]
                lines.append(f"  basis step omega_ch {a} -> {b} at fixed Phi: " + "; ".join(
                    f"Phi({om}) {mp.nstr(L[(om, b)][u][0] - L[(om, a)][u][0], 8)} (its Q_pole share "
                    f"{mp.nstr(L[(om, b)][u][1] - L[(om, a)][u][1], 4)})" for om in both))
                st = [mp.mpf(L[(om, b)][u][0] - L[(om, a)][u][0]) for om in both if om >= 4]
                if len(st) > 1:
                    lines.append(f"    from Phi(4) on: {mp.nstr(min(st), 8)} to {mp.nstr(max(st), 8)}, spread "
                                 f"{mp.nstr((max(st) - min(st)) / abs(sum(st) / len(st)), 3)} of its mean")
                for o1, o2 in zip(both, both[1:]):
                    sa = L[(o2, a)][u][0] - L[(o1, a)][u][0]
                    sb = L[(o2, b)][u][0] - L[(o1, b)][u][0]
                    ds = L[(o1, b)][u][0] - L[(o1, a)][u][0]
                    lines.append(f"  Phi step {o1} -> {o2} (alone not an I1 value: constants 0): on omega_ch {a} "
                                 f"{mp.nstr(sa, 8)}, on omega_ch {b} {mp.nstr(sb, 8)}; b - a (the cross term, an I1 "
                                 f"value) {mp.nstr(sb - sa, 6)}, {mp.nstr(abs(sb - sa) / abs(sb), 3)} of b's step and "
                                 f"{mp.nstr(abs(sb - sa) / abs(ds), 3)} of the basis step at Phi({o1})")
                if u != "B+Q":
                    lines.append(f"  node by node (no estimator): D(Phi, k) = k [smooth_{u}(omega_ch {b}) - "
                                 f"smooth_{u}(omega_ch {a})]; per panel, max_k |D(Phi', k) - D(Phi, k)| / max_k "
                                 "|D(Phi, k)| for consecutive Phi:")
                    for o1, o2 in zip(both, both[1:]):
                        parts_ = []
                        for pan in ("P0", "P1", "P2"):
                            def D(om):
                                ra = {r["k"]: r for r in recs[(om, a)]["rows"] if r["panel"] == pan}
                                rb = {r["k"]: r for r in recs[(om, b)]["rows"] if r["panel"] == pan}
                                return {k: mp.mpf(k) * (mp.mpf(rb[k][f"{u} smooth"]) - mp.mpf(ra[k][f"{u} smooth"]))
                                        for k in ra}
                            d1, d2 = D(o1), D(o2)
                            top = max(abs(v) for v in d1.values())
                            parts_.append(f"{pan} {mp.nstr(max(abs(d2[k] - d1[k]) for k in d1) / top, 3)} "
                                          f"(max |D| {mp.nstr(top, 4)})")
                        lines.append(f"    Phi {o1} -> {o2}: " + "; ".join(parts_))
    gaps = json.load(open(F.GAP_OUT, encoding="utf-8")) if os.path.exists(F.GAP_OUT) else {}
    with mp.workdps(30):
        hit = [(key, r) for key, r in sorted(recs.items()) if f"{key[0]} {key[1]} {SEP_LADDER} extra0" in gaps]
        agree = all(r["k0"] == g["k0"] and all(abs(mp.mpf(r["limit"][u]) - mp.mpf(g["limit"][u])) < mp.mpf("1e-14")
                                                and r["A1 direct"][u] == mp.nstr(mp.mpf(g["A1 direct"][u]), 16)
                                                for u in PARTS)
                    for (key, r), g in ((h, gaps[f"{h[0][0]} {h[0][1]} {SEP_LADDER} extra0"]) for h in hit))
    lines.append(f"against run 117's gaps records (he_el1p_pwf_gaps.json, the same channels and Phi): {len(hit)} of "
                 f"{len(recs)} records there; k0 equal, limits equal to 1e-14 and A1's parts equal: {agree}")
    lines.append("guards (a) and (e) per record: " + "; ".join(
        f"({om}, {c}): (a) max {max(abs(float(v)) for r in recs[(om, c)]['rows'] if '(a)' in r for v in r['(a)'].values()):.1e}, "
        f"(e) max {max(abs(float(v)) for r in recs[(om, c)]['rows'] if '(e)' in r and isinstance(r['(e)'], dict) for v in r['(e)'].values()):.1e}"
        for om, c in sorted(recs)))
    lines.append("seconds per record (phi, attach, rows on workers): " + "; ".join(
        f"({om}, {c}): {recs[(om, c)]['seconds phi']}, {recs[(om, c)]['seconds attach']}, "
        f"{recs[(om, c)]['seconds rows']} on {recs[(om, c)]['workers']}" for om, c in sorted(recs)))
    print("\n".join(lines))
    return lines


SEP_EXTRA = SEP + "_extra"      # run 118 after the push: chan_for's r2xa channels at omega_ch 2 with extra 1


def extra_read(path_a=SEP, path_b=SEP_EXTRA, omega_ch=2):
    """The extra step (extra 0 -> 1 at omega_ch) at each common Phi through `lin`, its change between Phi (the cross
    term) and node by node, as sep_read does for the omega_ch step."""
    ra = {om: r for (om, c), r in sep_records(path_a).items() if c == omega_ch}
    rb = {}
    for f in sorted(os.listdir(path_b)):
        if f.endswith(".json"):
            r = json.load(open(os.path.join(path_b, f), encoding="utf-8"))
            if r["omega_ch"] == omega_ch:
                rb[r["omega"]] = r
    oms = sorted(set(ra) & set(rb))
    lines = [f"he_el1p_pwf_rows.py extra_read (W3c run 118): the extra step, chan_for's {SEP_LADDER} channels at omega_ch "
             f"{omega_ch} with extra 0 ({next(iter(ra.values()))['channels']}) -> extra 1 "
             f"({next(iter(rb.values()))['channels']}), at Phi{oms}, through `lin` (as sep_read). Exploratory; never a "
             "basis of the rule. Estimates; no value of E_L1."]
    with mp.workdps(40):
        for u in PARTS + ("B+Q",):
            def li(r):
                return (lin(r, "B")[0] + lin(r, "Q")[0]) if u == "B+Q" else lin(r, u)[0]
            st = {om: li(rb[om]) - li(ra[om]) for om in oms}
            lines.append(f"part {u}: extra step at fixed Phi: " + "; ".join(f"Phi({om}) {mp.nstr(v, 8)}"
                                                                         for om, v in st.items()))
            for o1, o2 in zip(oms, oms[1:]):
                lines.append(f"  cross term Phi {o1} -> {o2}: {mp.nstr(st[o2] - st[o1], 6)} "
                             f"({mp.nstr(abs(st[o2] - st[o1]) / abs(st[o1]), 3)} of the step)")
                if u != "B+Q":
                    parts_ = []
                    for pan in ("P0", "P1", "P2"):
                        def D(om):
                            xa = {r["k"]: r for r in ra[om]["rows"] if r["panel"] == pan}
                            xb = {r["k"]: r for r in rb[om]["rows"] if r["panel"] == pan}
                            return {k: mp.mpf(k) * (mp.mpf(xb[k][f"{u} smooth"]) - mp.mpf(xa[k][f"{u} smooth"]))
                                    for k in xa}
                        d1, d2 = D(o1), D(o2)
                        top = max(abs(v) for v in d1.values())
                        parts_.append(f"{pan} {mp.nstr(max(abs(d2[k] - d1[k]) for k in d1) / top, 3)} "
                                      f"(max |D| {mp.nstr(top, 4)})")
                    lines.append("  node by node: " + "; ".join(parts_))
    lines.append("seconds per record (phi, attach, rows on workers): " + "; ".join(
        f"Phi({om}): {r['seconds phi']}, {r['seconds attach']}, {r['seconds rows']} on {r['workers']}"
        for om, r in sorted(rb.items())))
    print("\n".join(lines))
    return lines


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "build":
        name, och, lad, ext, wk, oms = a[1], int(a[2]), a[3], int(a[4]), int(a[5]), a[6]
        pan = tuple(a[7].split(",")) if len(a) > 7 else R.DEFAULT_PANELS
        build(name, och, lad, ext, wk, [int(x) for x in oms.split(",")], pan)
    elif a and a[0] == "merge":
        merge(a[1], int(a[2]))
    elif a and a[0] == "smoke":
        ok, lines = smoke(int(a[1]) if len(a) > 1 else 2)
        with open(os.path.join(HERE, "he_el1p_pwf_rows_smoke_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        sys.exit(0 if ok else 1)
    elif a and a[0] == "sep":
        sep(int(a[1]), [int(x) for x in a[2].split(",")], int(a[3]) if len(a) > 3 else 2)
    elif a and a[0] == "sep_read":
        lines = sep_read()
        with open(os.path.join(HERE, "he_el1p_pwf_sep_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    elif a and a[0] == "extra_read":
        lines = extra_read()
        with open(os.path.join(HERE, "he_el1p_pwf_sep_extra_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    else:
        raise SystemExit(__doc__)
