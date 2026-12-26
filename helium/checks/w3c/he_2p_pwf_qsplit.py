"""P_pwf's Q part of 2³P split by Q's terms at k > 0, on one channel basis (W3c run 91; NOTES.md section 107). Blind to
the lead (section 0). Every value on a finite basis is an estimate; nothing is compared with the lead's or a published
value. No integral over k for a value, no value of E_L1, no QED number.

Why: P_pwf's extra steps (one more power on Phi's own exponent sets in every channel, he_2p_pwf.rows' extra) shrink
slowly for the Q part (run 90, section 106: its k dT at k = 1e4 steps by ratios 0.57 to 0.70 per power, a flat offset
from k = 500 on that does not follow the Q gap). Run 70 (section 84, he_2p_pwf.q_split) found the Q part's large-k
limit's gap on r4 all in Q's nuclear terms -(Z/4)(1/r1 + 1/r2) and none in its e-e term 1/(2r). This asks the same
of the rows: which of Q's terms carries the slow extra steps at k = 1e3 to 1e5?

Q = Q_n + Q_e (he_2p_pwf.QPARTS) and T_Q is linear in its source, so with u_w = q_w - <w> b (q_w: he_2p_pwf.q_vectors
with the weight w) the rows split as T_Q = T_n + T_e, each by he_2p_pwf.rows' formula (the 2³S pole of the ³S channel
deflated, sgn -1): T_w(k) = -[2 W_S (s^T u_w) c/(N (k0 - k)) - 2 W_S u_w,perp^T M_S^-1 b_perp/N
+ sum_{Pe, De} 2 W_L u_w^T ((E - k) S_L - H_L)^-1 b_L/N]. Each part's basis limit lim k T_w = 2 sum_L W_L u_w^T S_L^-1
b_L/N is set beside its direct value -2 [<w Phi|lap_P Phi> - <w> <Phi|lap_P Phi>]/N (q_split's route).

Checks: <Q_n> + <Q_e> = <Q> (he_2p_pwf.closed_q); T_n + T_e at each node against T_Q of the stored record of the same
basis in he_2p_pwf_gap_rows.json (one q vector there, two here: the same code, so this tests the split's bookkeeping,
not the code); the limits' sum against the stored Q limit; the direct values' sum against A1's stored Q part.

Run 92 (section 108): `low` reads a step between two ladders at one extraN by Q's terms (default r2xq -> r2xql at
extra1, the step below 10), and `rows` takes others=O1,O2,... (the steep pairs' other exponents, he_2p_pwf.rows'
others), stored under "... others O1,O2,...".

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_qsplit.py rows LADDER [OMEGA [WORKERS [approx] [extraN]
      [others=O1,O2,...]]]
      python helium/checks/w3c/he_2p_pwf_qsplit.py steps [LADDER [TOP]]                  (default r2xa 2)
      python helium/checks/w3c/he_2p_pwf_qsplit.py low [LADDER_A LADDER_B [EXTRA]]     (default r2xq r2xql 1)
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_dpsi as dp  # noqa: E402
import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402

OUT = os.path.join(HERE, "he_2p_pwf_qsplit_rows.json")
KS = ("0", "100", "1000", "10000", "100000")
PARTS = tuple(pw.QPARTS)        # ("nuclear", "e-e")


def store(key, r):
    """Add one record to OUT under a lock (two jobs may finish together)."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_pwf_qsplit_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[key] = r
        tmp = f"{OUT}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, OUT)


def rows(omega, ladder, workers=2, ks=KS, approx=False, extra=0, others=None):
    """T_n(k) and T_e(k) at the nodes ks on chan_for(omega, steep = LADDERS[ladder], extra), with each part's <w>,
    basis limit and direct value (see the module's text). others (run 92): the exponents paired with the channels'
    steep electron, as he_2p_pwf.rows' others (chan_for's default 3/5 and 2)."""
    import he_2p_pk as pk
    import he_2p_pk_approx as pka
    pg.install()
    hv = pw.hv
    mp.mp.dps = pw.ea.DPS
    if others:
        C.chan_for.__defaults__ = (0, (), tuple(others))
    t0 = time.time()
    st = dp.State(omega)
    steep = pw.LADDERS[ladder]
    ch = (pka.Channels if approx else pk.Channels)(omega, prec=pw.PREC, extra=extra, steep=steep)
    chan = C.chan_for(omega, pw.SETS, extra, steep=steep)
    t1 = time.time()
    pair = (st.vec.V[1], st.vec.V[2])
    X, Lp = pair, pw.lap_P_vec(st.vec)
    Nh = hv.vec_dot(X, X)
    pl = hv.vec_dot(X, Lp)
    qav, _, _ = pw.closed_q(st)
    qv, wav, direct = {}, {}, {}
    for name in PARTS:
        w = pw.QPARTS[name]
        qv[name] = pw.q_vectors(chan, pair, w, workers=workers)
        wav[name] = hv.vec_dot(X, X, w) / Nh
        direct[name] = -2 * (hv.vec_dot(X, Lp, w) - wav[name] * pl) / Nh
    t2 = time.time()
    out = {"omega": omega, "ladder": ladder, "channels": {L: len(b) for L, b in chan.items()},
           "<Q>": mp.nstr(qav, 20), "<w>": {n: mp.nstr(v, 20) for n, v in wav.items()},
           "<w> sum - <Q>": mp.nstr(wav["nuclear"] + wav["e-e"] - qav, 3),
           "direct": {n: mp.nstr(v, 16) for n, v in direct.items()}}
    if approx:
        out["approx"] = True
    if extra:
        out["extra"] = extra
    if others:
        out["others"] = list(C.chan_for.__defaults__[2])
    with ch._ctx():
        N = ch.N
        nv = flint.arb(N)
        out["N channels - N direct"] = mp.nstr(mp.mpf(nv.mid().str(40, radius=False)) - Nh, 3)
        src = {}
        for L in chan:
            b = ch.data[L]["b"]
            src[L] = {n: flint.arb_mat([[flint.arb(mp.nstr(v, pw.ea.DPS + 5))] for v in qv[n][L]])
                      - flint.arb(mp.nstr(wav[n], pw.ea.DPS + 5)) * b for n in PARTS}
        d = ch.data["S"]
        WS = flint.arb(C.WEIGHTS["S"])
        s_dot = {n: (d["s"].transpose() * src["S"][n])[0, 0] for n in PARTS}
        perp = {n: src["S"][n] - d["Ss"] * s_dot[n] for n in PARTS}
        resid = {n: -2 * WS * s_dot[n] * d["c"] / N for n in PARTS}
        out["k0"] = ch.k0.mid().str(20, radius=False)
        out["residue"] = {n: v.mid().str(16, radius=False) for n, v in resid.items()}
        lim = {n: flint.arb(0) for n in PARTS}
        for L in chan:
            e = ch.data[L]
            y = e["S"].solve(e["b"], algorithm="approx")
            for n in PARTS:
                lim[n] += 2 * flint.arb(C.WEIGHTS[L]) * (src[L][n].transpose() * y)[0, 0] / N
        out["limit"] = {n: v.mid().str(16, radius=False) for n, v in lim.items()}
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            M = d["H"] - (ch.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
            y = M.solve(d["bperp"], algorithm="approx")
            row = {n: resid[n] / (ch.k0 - k) + 2 * WS * (perp[n].transpose() * y)[0, 0] / N for n in PARTS}
            for L in ("Pe", "De"):
                e = ch.data[L]
                y = (e["H"] - (ch.E - k) * e["S"]).solve(e["b"], algorithm="approx")
                for n in PARTS:
                    row[n] += 2 * flint.arb(C.WEIGHTS[L]) * (src[L][n].transpose() * y)[0, 0] / N
            entry = {"k": kstr, **{n: v.mid().str(20, radius=False) for n, v in row.items()}}
            table.append(entry)
            print(f"  k {kstr:>7}: T_n {mp.nstr(mp.mpf(entry['nuclear']), 14):>20}  T_e {mp.nstr(mp.mpf(entry['e-e']), 14):>20}"
                  f"  sum {mp.nstr(mp.mpf(entry['nuclear']) + mp.mpf(entry['e-e']), 14)}", flush=True)
        out["rows"] = table
    out["seconds"] = dict(channels=round(t1 - t0), q=round(t2 - t1), rows=round(time.time() - t2))
    print(f"qsplit omega {omega}, ladder {ladder}, extra {extra}: {out['channels']}; <w> {out['<w>']} (sum - <Q> "
          f"{out['<w> sum - <Q>']}); limits {out['limit']}; direct {out['direct']}; N channels - N direct "
          f"{out['N channels - N direct']}; seconds {out['seconds']}", flush=True)
    return out


def against_record(r):
    """The split record r against he_2p_pwf_gap_rows.json's record of the same basis: T_n + T_e - T_Q at each node
    both hold, the limits' sum minus the stored Q limit, the direct values' sum minus A1's stored Q part."""
    mp.mp.dps = 30
    key = f"{r['omega']} {r['ladder']}" + (f" extra{r['extra']}" if r.get("extra") else "") + (
        f" others {','.join(r['others'])}" if r.get("others") else "")
    g = json.load(open(pg.OUT))[key]
    assert g["channels"] == r["channels"] and g["<Q>"] == r["<Q>"], key
    rq = {e["k"]: mp.mpf(e["Q"]) for e in g["rows"]}
    nodes = [(e["k"], mp.mpf(e["nuclear"]) + mp.mpf(e["e-e"]) - rq[e["k"]]) for e in r["rows"] if e["k"] in rq]
    lim = sum(mp.mpf(r["limit"][n]) for n in PARTS) - mp.mpf(g["limit"]["Q"])
    dr = sum(mp.mpf(r["direct"][n]) for n in PARTS) - mp.mpf(g["A1 direct"]["Q"])
    return {"key": key, "nodes": nodes, "limit": lim, "direct": dr}


def steps(ladder="r2xa", top=2):
    """The split records "4 LADDER" and "4 LADDER extraN" (N <= top, those stored): per part, each record's gap (limit -
    direct), and each step extra(N-1) -> extraN's change of k T at every node (k > 0) with its ratio to the step before,
    the sum of the parts against run 90's full Q step (he_2p_pwf_gap_rows.json) at k = 1e4."""
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    recs = {0: allr[f"4 {ladder}"]} if f"4 {ladder}" in allr else {}
    recs.update({n: allr[f"4 {ladder} extra{n}"] for n in range(1, top + 1) if f"4 {ladder} extra{n}" in allr})
    for n, x in recs.items():
        assert (x.get("extra") or 0) == n and x["<w>"] == recs[min(recs)]["<w>"] and x["direct"] == recs[min(recs)]["direct"]
    out = {"gaps": {n: {p: mp.mpf(x["limit"][p]) - mp.mpf(x["direct"][p]) for p in PARTS} for n, x in recs.items()},
           "checks": {n: against_record(x) for n, x in recs.items()}, "steps": {}}
    kt = {n: {e["k"]: {p: mp.mpf(e["k"]) * mp.mpf(e[p]) for p in PARTS} for e in x["rows"]} for n, x in recs.items()}
    for n in sorted(recs):
        if n - 1 not in recs:
            continue
        st = {}
        for k in kt[n]:
            if k == "0" or k not in kt[n - 1]:
                continue
            st[k] = {p: kt[n][k][p] - kt[n - 1][k][p] for p in PARTS}
            prev = out["steps"].get(n - 1, {}).get(k)
            if prev:
                st[k]["ratio"] = {p: st[k][p] / prev[p] for p in PARTS}
        out["steps"][n] = st
    return out


def print_steps(ladder="r2xa", top=2):
    v = steps(ladder, top)
    print(f"W3c run 91: P_pwf's Q part of 2³P at omega 4 on {ladder} split by Q's terms, nuclear -(Z/4)(1/r1 + 1/r2) and "
          "e-e 1/(2r), and its extra steps by part (NOTES.md section 107). Estimates on finite bases.", flush=True)
    for n, c in v["checks"].items():
        print(f"  extra{n}: check against {c['key']!r} of he_2p_pwf_gap_rows.json: T_n + T_e - T_Q at "
              + ", ".join(f"k {k} {mp.nstr(x, 3)}" for k, x in c["nodes"])
              + f"; limits {mp.nstr(c['limit'], 3)}; direct {mp.nstr(c['direct'], 3)}", flush=True)
        print(f"    gaps (limit - direct): " + ", ".join(f"{p} {mp.nstr(g, 6)}" for p, g in v["gaps"][n].items()))
    for n, st in v["steps"].items():
        print(f"  step extra{n - 1} -> extra{n}, change of k T:")
        for k, w in st.items():
            print(f"    k {k:>6}: " + ", ".join(
                f"{p} {mp.nstr(w[p], 5)}" + (f" (ratio {mp.nstr(w['ratio'][p], 4)})" if "ratio" in w else "")
                for p in PARTS) + f"; sum {mp.nstr(w['nuclear'] + w['e-e'], 5)}", flush=True)


def lowstep(low=("r2xq", "r2xql"), extra=1, ref="r2xa"):
    """Run 92 (section 108): a step between two ladders at the same extraN by Q's terms (default the step below 10,
    r2xq -> r2xql: steep pairs 5/4, 5/2 and 5 added), from the split records "4 LADDER extraN" of both: per part each
    record's gap (limit - direct), the step's change of k T at every node both hold (k > 0) with the nuclear part's
    share, the parts' sum against the full Q step of he_2p_pwf_gap_rows.json at the nodes its two records hold, and the
    extra step 0 -> 1 on `ref` by parts at the same nodes (section 107), for scale."""
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    sfx = f" extra{extra}" if extra else ""
    a, b = (allr[f"4 {lad}{sfx}"] for lad in low)
    for x in (a, b):
        assert (x.get("extra") or 0) == extra and x["<w>"] == a["<w>"] and x["direct"] == a["direct"], x["ladder"]
    g = json.load(open(pg.OUT))
    ga, gb = (g[f"4 {lad}{sfx}"] for lad in low)
    out = {"channels": (a["channels"], b["channels"]),
           "gaps": {lad: {p: mp.mpf(x["limit"][p]) - mp.mpf(x["direct"][p]) for p in PARTS} for lad, x in zip(low, (a, b))},
           "checks": {lad: against_record(x) for lad, x in zip(low, (a, b))}, "step": {}}
    kt = [{e["k"]: {p: mp.mpf(e["k"]) * mp.mpf(e[p]) for p in PARTS} for e in x["rows"]} for x in (a, b)]
    fq = [{e["k"]: mp.mpf(e["k"]) * mp.mpf(e["Q"]) for e in x["rows"]} for x in (ga, gb)]
    r0, r1 = allr[f"4 {ref}"], allr[f"4 {ref} extra1"]
    kr = [{e["k"]: {p: mp.mpf(e["k"]) * mp.mpf(e[p]) for p in PARTS} for e in x["rows"]} for x in (r0, r1)]
    for k in kt[1]:
        if k == "0" or k not in kt[0]:
            continue
        w = {p: kt[1][k][p] - kt[0][k][p] for p in PARTS}
        w["share"] = w["nuclear"] / (w["nuclear"] + w["e-e"])
        if k in fq[0] and k in fq[1]:
            w["full Q step"] = fq[1][k] - fq[0][k]
        if k in kr[0] and k in kr[1]:
            w["extra step on ref"] = {p: kr[1][k][p] - kr[0][k][p] for p in PARTS}
        out["step"][k] = w
    return out


def print_lowstep(low=("r2xq", "r2xql"), extra=1):
    v = lowstep(low, extra)
    print(f"W3c run 92: P_pwf's Q part of 2³P at omega 4, the step {low[0]} -> {low[1]} at extra{extra} split by Q's terms, "
          "nuclear -(Z/4)(1/r1 + 1/r2) and e-e 1/(2r) (NOTES.md section 108). Estimates on finite bases.", flush=True)
    for lad, c in v["checks"].items():
        print(f"  {lad} extra{extra}: check against {c['key']!r} of he_2p_pwf_gap_rows.json: T_n + T_e - T_Q at "
              + ", ".join(f"k {k} {mp.nstr(x, 3)}" for k, x in c["nodes"])
              + f"; limits {mp.nstr(c['limit'], 3)}; direct {mp.nstr(c['direct'], 3)}", flush=True)
        print(f"    gaps (limit - direct): " + ", ".join(f"{p} {mp.nstr(gp, 6)}" for p, gp in v["gaps"][lad].items()))
    print(f"  channels {v['channels'][0]} -> {v['channels'][1]}; gap steps: " + ", ".join(
        f"{p} {mp.nstr(v['gaps'][low[1]][p] - v['gaps'][low[0]][p], 5)}" for p in PARTS))
    print(f"  step {low[0]} -> {low[1]}, change of k T:")
    for k, w in v["step"].items():
        line = (f"    k {k:>6}: " + ", ".join(f"{p} {mp.nstr(w[p], 5)}" for p in PARTS)
                + f"; sum {mp.nstr(w['nuclear'] + w['e-e'], 5)} (nuclear share {mp.nstr(w['share'], 4)})")
        if "full Q step" in w:
            line += f"; full Q step {mp.nstr(w['full Q step'], 5)}"
        if "extra step on ref" in w:
            line += "; over the extra step 0 -> 1 on r2xa: " + ", ".join(
                f"{p} {mp.nstr(w[p] / w['extra step on ref'][p], 4)}" for p in PARTS)
        print(line, flush=True)


def main(argv):
    if argv and argv[0] == "low":        # run 92: low [LADDER_A LADDER_B [EXTRA]]
        print_lowstep(tuple(argv[1:3]) if len(argv) > 2 else ("r2xq", "r2xql"), int(argv[3]) if len(argv) > 3 else 1)
        return
    if argv and argv[0] == "steps":
        print_steps(argv[1] if len(argv) > 1 else "r2xa", int(argv[2]) if len(argv) > 2 else 2)
        return
    if argv and argv[0] == "rows":
        lad = argv[1]
        om = int(argv[2]) if len(argv) > 2 else 4
        wk = int(argv[3]) if len(argv) > 3 else 2
        words = argv[4:]
        extra = next((int(w[5:]) for w in words if w.startswith("extra") and w[5:].isdigit()), 0)
        others = next((tuple(w[7:].split(",")) for w in words if w.startswith("others=")), None)   # run 92
        approx = "approx" in words
        print(f"W3c run 91: P_pwf's Q part of 2³P split by Q's terms on channel ladder {lad} at omega {om}, extra {extra}"
              f"{', approx' if approx else ''} (NOTES.md section 107). Estimates.", flush=True)
        r = rows(om, lad, wk, approx=approx, extra=extra, others=others)
        store(f"{om} {lad}" + (f" extra{extra}" if extra else "") + (f" others {','.join(others)}" if others else ""), r)
        c = against_record(r)
        print(f"check against {c['key']!r}: T_n + T_e - T_Q " + ", ".join(f"k {k} {mp.nstr(x, 3)}" for k, x in c["nodes"])
              + f"; limits {mp.nstr(c['limit'], 3)}; direct {mp.nstr(c['direct'], 3)}", flush=True)
        return
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
