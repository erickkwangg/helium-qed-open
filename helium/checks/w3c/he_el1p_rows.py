"""W3c run 117: the row driver for P_ver's part of rule HE2P-E1's draft (E_L1 of helium 2³P; NOTES.md sections 128 to
133), A DRAFT. Blind to the lead (section 0).

NOT THE RULE, AND NO ROW OF THE RULE. Rule HE2P-E1 is fixed only when a blind run pushes its full text and code (Phi's
omega, the bases, the u terms, the guards) before any row of its bases (section 128). No set of the rule is named here:
`build` takes a channel basis by its words, and the only basis this file ever runs itself is `smoke`'s, the first few
functions of omega_ch 2 bases, which is never a basis of the rule. P_pwf's rows (T_A and T_Q) are not in this file.

What it does (sections 130 to 132's split route, he_el1p_pver.py, unchanged): one channel build (he_el1p_pver.channel:
the basis, H and S, H_B's parts HB0, Qm, Sm; in 3S also the 2³S state), then for each Phi of a list he_el1p_pver.phi
and attach (Phi's sources on the basis, seconds), the record's header (c_L, a_L; in 3S k0, alpha W_S/N, beta W_S/N and
E_s, with he_2p_verk.SPole made once per Phi), and the rows at the nodes. The node solves, each independent of the
others, run in worker processes forked after the header (the matrices shared copy-on-write, as in he_el3p_rows.py),
since in one process they would take 0.05 to 1.5 hours per Phi and channel at omega_ch 5 (section 130's `costs`,
estimates). Each header field and each node's row is made by exactly the operations of he_el1p_pver.rows, so the record
equals rows's to every digit (`smoke`; tests/test_w3c_el1p_rows.py).

Nodes, by panel: P0, P1, P2, G(12)'s 12 nodes each (he_el2.weights, the 45-digit strings of every W3c rule's rows), in
increasing k; and X, the 16 stored nodes of he_2p_ver_lnk.KS (0, 1, 10, ..., 10^5; six of them above K = 10^4), which
section 128's open item 7 may add (36 or 52 nodes). Default P0, P1, P2.

Guards, at nodes named by panel and index:
    (a) 3S only, at index 6 of each G(12) panel (k about 0.210, 13.34, 1 334): the plain approximate solve of the full
        row (he_2p_verk.plain_F, no split) minus the split's full row (smooth plus pole parts);
    (e) at P2's last node (k about 9 584.3): the certified (ball) solve of the full row minus the record's full row,
        and the certified row's radius.

Output: he_el1p_rows/<NAME>_phi<omega_Phi>[_<PANELS>].json, one file per Phi of a build (the panels joined in the name
when not P0, P1, P2); `merge NAME OMEGA_PHI` joins panel files into he_el1p_rows/<NAME>_phi<omega_Phi>.json, after
checking that every part has the same basis, Phi and header to every digit and that the nodes are covered once.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rows.py build NAME L OMEGA_CH LADDER VARIANT WORKERS OMEGAS_PHI [PANELS]
          (L one of S, Pe, De; VARIANT in he_el1p_pver's words, quoted; OMEGAS_PHI and PANELS comma lists, e.g. 6,7
          and P0,P1,P2,X)
      python helium/checks/w3c/he_el1p_rows.py merge NAME OMEGA_PHI
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rows.py stored [WORKERS [CASES]]
          (the basis of a stored record of runs 115 and 116 (STORED_CASES, a comma list; default s2a, 'S 7 2 r2xa
          cap+1 cmax2', 336 functions, about 2.5 minutes on 3 workers) rebuilt by the driver with Phi(7) on all 52
          nodes, against that record; output he_el1p_rows_stored_output.txt, which s2a starts and other cases extend)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rows.py smoke [WORKERS]
          (the first SMOKE_N functions of one omega_ch 2 basis per channel, Phi(2) and Phi(3), all four panels: the
          driver's records against he_el1p_pver.rows, digit for digit, and their times; output
          he_el1p_rows_smoke_output.txt; files under /tmp, never he_el1p_rows/)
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

import he_el1p_pver as P  # noqa: E402

OUT = os.path.join(HERE, "he_el1p_rows")
PANELS = ("P0", "P1", "P2", "X")
DEFAULT_PANELS = ("P0", "P1", "P2")
GUARD_A = 6                     # index of guard (a)'s node in each G(12) panel (3S only)
HEADER = ("omega_phi", "omega_ch", "ladder", "variant", "chan", "sizes", "E", "<H_B>", "<P^2>", "c_L", "a_L")
POLE = ("k0", "alpha W_S/N", "beta W_S/N", "E_s")
# smoke's bases: (L, omega_ch, ladder, variant, functions taken from the front of the basis); never a basis of the rule
SMOKE = (("S", 2, "r2xa", "cap+0", 20), ("Pe", 2, "r2xa", "base", 10), ("De", 2, "r2x", "base", 10))
SMOKE_PHI = (2, 3)

_W = {}


def nodes(panels=DEFAULT_PANELS):
    """[(panel, i, k string)]: G(12)'s panels in increasing k (he_el2.weights), then X (he_2p_ver_lnk.KS)."""
    import he_2p_ver_lnk as vl
    import he_el2
    bad = set(panels) - set(PANELS)
    if bad:
        raise ValueError(f"panels {sorted(bad)}; known {PANELS}")
    g = he_el2.weights()
    out = []
    with mp.workdps(60):
        for p in ("P0", "P1", "P2"):
            if p in panels:
                ks = sorted((k for k, (q, _) in g.items() if q == p), key=mp.mpf)
                out += [(p, i, k) for i, k in enumerate(ks)]
    if "X" in panels:
        out += [("X", i, k) for i, k in enumerate(vl.KS)]
    return out


def flags(L, panel, i, n_in_panel):
    f = ""
    if L == "S" and panel in ("P0", "P1", "P2") and i == GUARD_A:
        f += "a"
    if panel == "P2" and i == n_in_panel - 1:
        f += "e"
    return f


def header(ch, ph, d):
    """The record's header by he_el1p_pver.rows's operations, in its order; in 3S also the SPole for the nodes."""
    vk = P._mods()[0]
    L = ch["L"]
    E, N, p2, hb_av = ph["E"], ph["N"], ph["<P^2>"], ph["<H_B>"]
    out = {"omega_phi": ph["omega_phi"], "omega_ch": ch["omega_ch"], "ladder": ch["ladder"], "variant": ch["variant"],
           "chan": L, "sizes": {L: ch["n"]}, "E": mp.nstr(E, 20), "<H_B>": mp.nstr(hb_av, 16), "<P^2>": mp.nstr(p2, 16),
           "seconds channel": ch["seconds"], "seconds phi": ph["seconds"], "seconds attach": d["seconds"]}
    work = {"L": L, "d": d, "prec": ch["prec"]}
    old = flint.ctx.prec
    flint.ctx.prec = ch["prec"]
    try:
        Ea, hb, Na = vk._a(E), vk._a(hb_av), vk._a(N)
        W = flint.arb(vk.C.WEIGHTS[L])
        work.update(Ea=Ea, hb=hb, Na=Na, W=W)
        if L == "S":
            k0 = d["k0"]
            sp = vk.SPole(d, Ea, k0, hb)
            out["k0"] = k0.mid().str(20, radius=False)
            out["alpha W_S/N"] = (W * sp.alpha / Na).mid().str(16, radius=False)
            out["beta W_S/N"] = (W * sp.beta / Na).mid().str(16, radius=False)
            out["E_s"] = d["Es"].mid().str(25, radius=False)
            work.update(sp=sp, k0=k0)
        z = d["S"].solve(d["b"], algorithm="approx")
        cl = W * (d["b"].transpose() * z)[0, 0] / (2 * Na)
        al = 2 * W * ((d["q"].transpose() * z)[0, 0] - (z.transpose() * d["QBE"] * z)[0, 0]) / Na
        out["c_L"] = {L: cl.mid().str(20, radius=False)}
        out["a_L"] = {L: al.mid().str(20, radius=False)}
    finally:
        flint.ctx.prec = old
    return out, work


def _row(job):
    """One node's row (he_el1p_pver.rows's operations) and its guards; runs in a worker with _W set before the fork."""
    panel, i, kstr, fl = job
    vk = P._mods()[0]
    w = _W
    L, d = w["L"], w["d"]
    Ea, hb, Na, W = w["Ea"], w["hb"], w["Na"], w["W"]
    t0 = time.time()
    old = flint.ctx.prec
    flint.ctx.prec = w["prec"]
    try:
        k = flint.arb(kstr)
        if L == "S":
            sp = w["sp"]
            t = k - w["k0"]
            sm = W * sp.smooth(k) / Na
            full = sm + W * (sp.beta / (t * t) + sp.alpha / t) / Na
            row = {"k": kstr, "S smooth": sm.mid().str(25, radius=False), "S": full.mid().str(25, radius=False)}
        else:
            full = W * vk.plain_F(d, Ea, k, hb) / Na
            row = {"k": kstr, L: full.mid().str(25, radius=False)}
        if "a" in fl:
            plain = W * vk.plain_F(d, Ea, k, hb) / Na
            row["(a)"] = (plain - full).mid().str(5, radius=False)
        if "e" in fl:
            try:
                cert = W * vk.plain_F(d, Ea, k, hb, ball=True) / Na
                row["(e)"] = (cert - full).mid().str(5, radius=False)
                row["(e) radius"] = cert.rad().str(5, radius=False)
            except (ValueError, ZeroDivisionError) as exc:     # the ball solve could not certify M_L(k)
                row["(e)"] = f"failed: {exc}"
    finally:
        flint.ctx.prec = old
    return {"panel": panel, "i": i, **row, "seconds": round(time.time() - t0, 2)}


def jobs(L, panels):
    ns = nodes(panels)
    count = {p: sum(1 for q, _, _ in ns if q == p) for p in panels}
    return [(p, i, k, flags(L, p, i, count[p])) for p, i, k in ns]


def run_rows(ch, ph, panels=DEFAULT_PANELS, workers=1):
    """The record of Phi on this channel build: header, then the rows (workers forked after the header)."""
    t0 = time.time()
    d = P.attach(ch, ph)
    out, work = header(ch, ph, d)
    _W.clear()
    _W.update(work)
    js = jobs(ch["L"], panels)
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


def fname(name, omega_phi, panels):
    tail = "" if tuple(panels) == DEFAULT_PANELS else "_" + "".join(panels)
    return f"{name}_phi{omega_phi}{tail}.json"


def write(rec, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(rec, fh, indent=1)
    os.replace(tmp, path)


def build(name, L, omega_ch, ladder, variant, workers, omegas_phi, panels=DEFAULT_PANELS, out_dir=OUT, basis=None,
          chan_workers=None):
    """One channel build, then one record per Phi, each written as it is made. Returns {omega_Phi: record}."""
    t0 = time.time()
    ch = P.channel(L, omega_ch, ladder, variant, chan_workers or workers, basis=basis)
    print(f"  {name}: channel {L} omega_ch {omega_ch} {ladder} {variant}: {ch['n']} functions, built in "
          f"{ch['seconds']} s", flush=True)
    made = {}
    for om in omegas_phi:
        ph = P.phi(om)
        rec = run_rows(ch, ph, panels, workers)
        rec = {"rule": "HE2P-E1 (draft; NOTES.md sections 128 to 133)", "name": name,
               "made_by": f"he_el1p_rows.py build {name} {L} {omega_ch} {ladder} '{variant}' {workers} {om} "
                          f"{','.join(panels)} (W3c)", **rec}
        rec["seconds total"] = round(time.time() - t0, 1)
        write(rec, os.path.join(out_dir, fname(name, om, panels)))
        made[om] = rec
        slow = max(rec["rows"], key=lambda r: r["seconds"])
        print(f"  {name} Phi({om}): c_{L} {rec['c_L'][L]}, a_{L} {rec['a_L'][L]}; {len(rec['rows'])} rows on "
              f"{workers} workers in {rec['seconds rows']} s (slowest node {slow['seconds']} s); Phi {ph['seconds']} s, "
              f"sources {rec['seconds attach']} s", flush=True)
    return made


def merge(name, omega_phi, out_dir=OUT):
    """Join the panel files of NAME at Phi(omega_Phi) into one record."""
    pre, whole = f"{name}_phi{omega_phi}_", f"{name}_phi{omega_phi}.json"
    parts = [json.load(open(os.path.join(out_dir, f), encoding="utf-8")) for f in sorted(os.listdir(out_dir))
             if f.startswith(pre) and f.endswith(".json")]
    if not parts:
        raise SystemExit(f"no panel files {pre}*.json in {out_dir}")
    keys = HEADER + (POLE if parts[0]["chan"] == "S" else ())
    for p in parts[1:]:
        for f in keys:
            if p[f] != parts[0][f]:
                raise SystemExit(f"{f} differs between panel files: {p[f]} and {parts[0][f]}")
    panels = [q for p in parts for q in p["panels"]]
    if len(set(panels)) != len(panels):
        raise SystemExit(f"a panel is in two files: {panels}")
    order = [q for q in PANELS if q in panels]
    want = nodes(order)
    got = [(r["panel"], r["i"], r["k"]) for p in parts for r in p["rows"]]
    if sorted(got) != sorted(want):
        raise SystemExit("the rows do not cover the panels' nodes once")
    byk = {(r["panel"], r["i"]): r for p in parts for r in p["rows"]}
    out = {f: parts[0][f] for f in ("rule", "name") + keys}
    out["panels"] = order
    out["parts"] = [p["made_by"] for p in parts]
    out["rows"] = [byk[(q, i)] for q, i, _ in want]
    write(out, os.path.join(out_dir, whole))
    return out


def same(rec, ref):
    """The fields he_el1p_pver.rows makes, compared digit for digit: [(field, equal)]."""
    keys = HEADER + (POLE if rec["chan"] == "S" else ())
    res = [(f, rec[f] == ref[f]) for f in keys]
    mine = [{k: v for k, v in r.items() if k in ref["rows"][0]} for r in rec["rows"]]
    res.append(("rows", mine == ref["rows"]))
    return res


def _timeless(rows):
    return [{k: v for k, v in r.items() if k != "seconds"} for r in rows]


def smoke(workers=2):
    """The driver on SMOKE's bases (never the rule's) against he_el1p_pver.rows, and its times."""
    lines = [f"he_el1p_rows.py smoke (W3c run 117): the driver's records against he_el1p_pver.rows, {workers} workers,",
             "panels P0, P1, P2, X (52 nodes); bases: the first functions of omega_ch 2 bases, never a basis of the rule;",
             "files under /tmp. Estimates; no value of E_L1."]
    tmp = tempfile.mkdtemp(prefix="he_el1p_rows_smoke_")
    whole_dir, panel_dir = os.path.join(tmp, "whole"), os.path.join(tmp, "panels")
    ok = True
    for L, och, lad, var, n in SMOKE:
        basis = (P.s_basis(och, lad, var) if L == "S" else P.basis_of(L, och, lad, var))[:n]
        made = build(f"smoke_{L}", L, och, lad, var, workers, SMOKE_PHI, PANELS, out_dir=whole_dir, basis=basis,
                     chan_workers=1)
        ch = P.channel(L, och, lad, var, 1, basis=basis)
        for om, rec in made.items():
            ph = P.phi(om)
            t = time.time()
            ref = P.rows(ch, ph, [k for _, _, k in nodes(PANELS)])
            ts = time.time() - t
            res = same(rec, ref)
            ok &= all(e for _, e in res)
            g = {key: [(r["panel"], r["i"], r[key]) for r in rec["rows"] if key in r]
                 for key in ("(a)", "(e)", "(e) radius")}
            lines.append(f"{L} {och} {lad} {var} (first {n}) Phi({om}): every field equal: "
                         f"{all(e for _, e in res)} {[f for f, e in res if not e] or ''}; driver rows "
                         f"{rec['seconds rows']} s on {workers} workers, he_el1p_pver.rows {ts:.1f} s in one; "
                         f"guards (a) {g['(a)']}, (e) {g['(e)']}, (e) radius {g['(e) radius']}")
        # panel files and merge: P0 and P1,P2,X built apart and merged equal the one-file record of Phi(2)
        for pan in (("P0",), ("P1", "P2", "X")):
            build(f"smoke_{L}", L, och, lad, var, workers, (2,), pan, out_dir=panel_dir, basis=basis, chan_workers=1)
        m = merge(f"smoke_{L}", 2, out_dir=panel_dir)
        whole = made[2]
        eq = _timeless(m["rows"]) == _timeless(whole["rows"]) and all(m[f] == whole[f] for f in HEADER)
        ok &= eq
        lines.append(f"{L}: merge of the panel files P0 and P1,P2,X equals the one-file record: {eq}")
    lines.append(f"all equal: {ok}")
    print("\n".join(lines))
    return ok, lines


# `stored`: bases of runs 115's and 116's stored records, rebuilt by the driver, against the stored record
# (he_el1p_pver_rows.json); (L, omega_ch, ladder, variant, omega_Phi)
STORED_CASES = {"s2a": ("S", 2, "r2xa", "cap+1 cmax2", 7),        # 336 functions (run 116)
                "de2": ("De", 2, "r2x", "set:5,3/5@2", 7),         # 365 functions (run 115)
                "s3a": ("S", 3, "r2xa", "cap+1 cmax2", 7)}         # 558 functions (run 116, after its first push)
STORED_RUN = {"s2a": "run 116", "de2": "run 115", "s3a": "run 116"}
STORED_CASE = STORED_CASES["s2a"]


def stored(workers=3, case=STORED_CASE, made_in="run 116"):
    """Rebuild one stored record's basis with the driver (all 52 nodes) and compare with the stored record."""
    L, och, lad, var, om = case
    t = time.time()
    tmp = tempfile.mkdtemp(prefix="he_el1p_rows_stored_")
    rec = build("stored", L, och, lad, var, workers, (om,), PANELS, out_dir=tmp)[om]
    key = P.key_of(L, om, och, lad, var)
    ref = json.load(open(P.OUT, encoding="utf-8"))[key]
    byk = {r["k"]: r for r in rec["rows"]}
    mine = [{k: v for k, v in byk[r["k"]].items() if k in r} for r in ref["rows"]]
    keys = HEADER + (POLE if L == "S" else ())
    res = [(f, rec[f] == ref[f]) for f in keys] + [("rows", mine == ref["rows"])]
    ok = all(e for _, e in res)
    g = [(r["panel"], r["i"], r["k"][:10], r.get("(a)"), r.get("(e)"), r.get("(e) radius")) for r in rec["rows"]
         if "(a)" in r or "(e)" in r]
    node = sorted(r["seconds"] for r in rec["rows"])
    lines = [f"he_el1p_rows.py stored (W3c run 117): the driver on the basis of the stored record {key!r} "
             f"(he_el1p_pver_rows.json, {made_in}), {workers} workers, all 52 nodes; files under /tmp. Estimates.",
             f"functions {rec['sizes'][L]}; fields equal: {res}",
             f"every field and row equal: {ok}",
             f"guards (panel, index, k, (a), (e), (e) radius): {g}",
             f"seconds: channel {rec['seconds channel']} on {workers} workers, Phi {rec['seconds phi']}, sources "
             f"{rec['seconds attach']}, rows (sources, header and nodes) {rec['seconds rows']} on {workers} workers; "
             f"per node {node[0]} to {node[-1]} (median {node[len(node) // 2]}), their sum {round(sum(node), 1)}; "
             f"the stored record's rows {ref['seconds rows']} in one process; total {round(time.time() - t, 1)}"]
    print("\n".join(lines))
    return ok, lines


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "build":
        name, L, och, lad, var, wk, oms = a[1], a[2], int(a[3]), a[4], a[5], int(a[6]), a[7]
        pan = tuple(a[8].split(",")) if len(a) > 8 else DEFAULT_PANELS
        build(name, L, och, lad, var, wk, [int(x) for x in oms.split(",")], pan)
    elif a and a[0] == "merge":
        merge(a[1], int(a[2]))
    elif a and a[0] == "stored":
        cases = a[2].split(",") if len(a) > 2 else ["s2a"]
        oks = []
        for c in cases:
            ok, lines = stored(int(a[1]) if len(a) > 1 else 3, STORED_CASES[c], STORED_RUN[c])
            oks.append(ok)
            path = os.path.join(HERE, "he_el1p_rows_stored_output.txt")
            first = c == "s2a" or not os.path.exists(path)       # s2a starts the file; other cases append to it
            with open(path, "w" if first else "a", encoding="utf-8") as fh:
                fh.write(("" if first else "\n") + f"case {c}:\n" + "\n".join(lines) + "\n")
        sys.exit(0 if all(oks) else 1)
    elif a and a[0] == "smoke":
        ok, lines = smoke(int(a[1]) if len(a) > 1 else 2)
        with open(os.path.join(HERE, "he_el1p_rows_smoke_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        sys.exit(0 if ok else 1)
    else:
        raise SystemExit(__doc__)
