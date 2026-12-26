"""W3c (blind checker), run 93: P_pwf of 2³P with the channels' steep pairs given a higher total-degree cap (NOTES.md
section 109). Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or a
published value. No integral over k, no value of E_L1, no QED number.

Sections 106 to 108 found that one more power on Phi's own exponent sets in the channels (he_2p_channels.chan_for's
`extra`) moves P_pwf's rows at omega 4 by steps that shrink slowly (0.53 to 0.67 per power), almost all in Q's nuclear
terms, and that neither steep pairs below the ladder's bottom 10 nor the steep pairs' missing exponent 5/2 explain it
(the extra step stays at 0.98 and 0.94 to 0.96 of its old size). Section 108's next guess: chan_for gives the steep
pairs (kappa, o) total degree <= omega - 1 (3 at omega 4), with the steep electron's power a <= 1 and c <= 1, while
`extra` raises only Phi's own sets. Near a nucleus Phi's other electron holds powers up to omega, which the steep pairs
then cannot follow; the Phi-scale functions that `extra` adds might be standing in for them, slowly.

chan_for_cap is chan_for with the steep pairs' cap raised by RAISE: total degree <= omega - 1 + RAISE, the same limits
a <= 1 and c <= 1 (and b <= 1, c <= 1 for ³Dᵉ's kind 1 in the order (o, kappa)). With RAISE = 0 it returns chan_for's
bases function by function (tests/test_w3c_2p_pwf_cap.py). chan_for is in rule HE2P-E3's import closure and must not
change, so `build` puts chan_for_cap in place of he_2p_channels.chan_for for one he_2p_pwf.rows call (rows,
he_2p_pk.Channels and he_2p_pk_approx.Channels look chan_for up on the module when they call it) and puts the original
back afterwards. he_2p_pwf.rows' `others` sets the defaults of whatever function is in place, so the word others=
works here too. Records go to their own file, he_2p_pwf_cap_rows.json, under he_2p_pwf_gap's keys plus " cap+RAISE".

The words amax=A and cmax=C also raise the steep pairs' other limits (the steep electron's power a <= A, and b <= A
for ³Dᵉ's reversed kind 1; r12's power c <= C; chan_for: 1 and 1); records then carry " amaxA" and " cmaxC" in their keys.

`capstep` reads the cap step at extra 0 and extraN against he_2p_pwf_gap_rows.json's records of the same ladder (same
Phi and delta psi, asserted), and the extra step extra(N-1) -> extraN on both bases, as he_2p_pwf_gap.others_step does
for `others`. The question: does the extra step shrink once the steep pairs have the higher cap?

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_cap.py build LADDER OMEGA WORKERS RAISE [gap] [approx] [extraN] [others=O1,O2,...] [amax=A] [cmax=C]
      python helium/checks/w3c/he_2p_pwf_cap.py sizes LADDER OMEGA RAISE [extraN] [others=O1,O2,...] [amax=A] [cmax=C]
      python helium/checks/w3c/he_2p_pwf_cap.py capstep [LADDER [RAISE [TOP [O1,O2,... | - [AMAX [CMAX]]]]]]  (default r2xa 1 1)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_cap.py chanrows LADDER OMEGA WORKERS [extraN] [others=O1,O2,...]
      python helium/checks/w3c/he_2p_pwf_cap.py chanstep [LADDER [TOP]]                                     (default r2xa 1)

`chanrows` and `chanstep` (run 93): he_2p_pwf.rows' delta psi (B) and Q parts channel by channel, on chan_for's own
bases (no swap), stored under "channels OMEGA LADDER[ extraN]", and the extra step per channel, to see which channel
carries the slow extra steps of sections 106 to 108.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_pwf as pw  # noqa: E402  (imports he_2p_dpsi, which sets the paths to R3c's code and helium/wavefunctions)
import he_2p_channels as C  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402

OUT = os.path.join(HERE, "he_2p_pwf_cap_rows.json")
RAISE = 0       # the steep pairs' cap is p_omega - 1 + RAISE; set by build and sizes
AMAX = 1        # the steep electron's power limit in the steep pairs (chan_for: 1)
CMAX = 1        # r12's power limit in the steep pairs (chan_for: 1)


def chan_for_cap(p_omega, sets, extra=0, steep=(), others=("3/5", "2")):
    """he_2p_channels.chan_for with the steep pairs' total degree <= p_omega - 1 + RAISE (chan_for: p_omega - 1), and
    their power limits a <= AMAX, c <= CMAX (chan_for: 1, 1); the same signature and defaults, so that he_2p_pwf.rows'
    `others` (which sets __defaults__) works on it."""
    chan = {"S": C.channel_basis("S", p_omega + 2 + extra, sets), "Pe": C.channel_basis("Pe", p_omega + extra, sets),
            "De": C.channel_basis("De", p_omega + extra, sets)}
    top = p_omega - 1 + RAISE
    for kap in steep:
        for o in others:
            chan["S"] += [f for f in C.channel_basis("S", top, [(kap, o)]) if f.a <= AMAX and f.c <= CMAX]
            chan["Pe"] += [f for f in C.channel_basis("Pe", top, [(kap, o)]) if f.a <= AMAX and f.c <= CMAX]
            chan["De"] += [(k, f) for k, f in C.channel_basis("De", top, [(kap, o)]) if f.a <= AMAX and f.c <= CMAX]
            chan["De"] += [(k, f) for k, f in C.channel_basis("De", top, [(o, kap)])
                           if k == 1 and f.b <= AMAX and f.c <= CMAX]
    return chan


class Swapped:
    """Within the block he_2p_channels.chan_for is chan_for_cap at the given limits; the original is put back after."""

    def __init__(self, raise_, amax=1, cmax=1):
        self.limits = (raise_, amax, cmax)

    def __enter__(self):
        global RAISE, AMAX, CMAX
        self.saved = (C.chan_for, RAISE, AMAX, CMAX)
        RAISE, AMAX, CMAX = self.limits
        C.chan_for = chan_for_cap
        return self

    def __exit__(self, *exc):
        global RAISE, AMAX, CMAX
        C.chan_for, RAISE, AMAX, CMAX = self.saved
        chan_for_cap.__defaults__ = (0, (), ("3/5", "2"))
        return False


def key_of(omega, ladder, extra=0, others=None, raise_=1, amax=1, cmax=1):
    return (f"{omega} {ladder}" + (f" extra{extra}" if extra else "") + (f" others {','.join(others)}" if others else "")
            + f" cap+{raise_}" + (f" amax{amax}" if amax != 1 else "") + (f" cmax{cmax}" if cmax != 1 else ""))


def _words(words):
    """extraN, others=O1,O2,..., amax=A and cmax=C from a build's or sizes' words."""
    extra = next((int(w[5:]) for w in words if w.startswith("extra")), 0)
    others = next((tuple(w[7:].split(",")) for w in words if w.startswith("others=")), None)
    amax = next((int(w[5:]) for w in words if w.startswith("amax=")), 1)
    cmax = next((int(w[5:]) for w in words if w.startswith("cmax=")), 1)
    return extra, others, amax, cmax


def store(key, r):
    """Add one record to OUT under a lock (two builds may finish together)."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_pwf_cap_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[key] = r
        tmp = f"{OUT}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, OUT)


def sizes(ladder, omega, raise_, extra=0, others=None, amax=1, cmax=1):
    """The channels' sizes on chan_for and on chan_for_cap (no matrices built)."""
    from states import STATE_SETUPS
    pg.install()
    sets = STATE_SETUPS["2^3P"]["sets"]
    steep = pw.LADDERS[ladder]
    kw = {"others": tuple(others)} if others else {}
    old = C.chan_for(omega, sets, extra, steep=steep, **kw)
    with Swapped(raise_, amax, cmax):
        new = C.chan_for(omega, sets, extra, steep=steep, **kw)
    return {L: len(b) for L, b in old.items()}, {L: len(b) for L, b in new.items()}


def build(ladder, omega, workers, raise_, words=()):
    ks = pg.KS_DENSE if "dense" in words else (pg.KS_GAP if "gap" in words else pg.KS)
    approx = "approx" in words
    extra, others, amax, cmax = _words(words)
    pg.install()
    print(f"W3c run 93: P_pwf's parts of 2³P on channel ladder {ladder} = {pw.LADDERS[ladder]} at omega {omega}, the "
          f"steep pairs' total degree <= omega - 1 + {raise_} (chan_for_cap), {extra} extra powers on Phi's own sets"
          + (f", steep pairs (kappa, o) with o in {others}" if others else "")
          + (f", steep pairs' a <= {amax} and c <= {cmax}" if (amax, cmax) != (1, 1) else "") + f", nodes {ks}"
          + (", approximate channels (he_2p_pk_approx)" if approx else "") + " (NOTES.md section 109). Estimates.",
          flush=True)
    with Swapped(raise_, amax, cmax):
        r = pw.rows(omega, ladder, workers, ks=ks, approx=approx, extra=extra, others=others)
    r["raise"] = raise_
    r["cap"] = omega - 1 + raise_
    if (amax, cmax) != (1, 1):
        r["amax"], r["cmax"] = amax, cmax
    store(key_of(omega, ladder, extra, others, raise_, amax, cmax), r)
    print(f"gap lim k T - A1 direct on {ladder} cap+{raise_}, omega {omega}: "
          + ", ".join(f"{k} {mp.nstr(v, 5)}" for k, v in pg.gaps(r).items()), flush=True)
    return r


def cap_step(ladder="r2xa", raise_=1, top=1, others=None, k="10000", amax=1, cmax=1):
    """For each extraN (N <= top) with both he_2p_pwf_gap's "4 LADDER[ extraN][ others O]" and this file's record with
    " cap+RAISE" stored, at the same Phi and delta psi (asserted): the cap step's gap difference and k dT at k per part;
    and the extra step extra(N-1) -> extraN at k on both bases, with the ratio new / old."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    g = json.load(open(pg.OUT))
    c = json.load(open(OUT))
    rec = {}
    for n in range(top + 1):
        base = f"4 {ladder}" + (f" extra{n}" if n else "") + (f" others {','.join(others)}" if others else "")
        cap = key_of(4, ladder, n, others, raise_, amax, cmax)
        if base in g and cap in c:
            rec[n] = (g[base], c[cap])
    ref = g[f"4 {ladder}"]
    out = {"channels": {}, "cap": {}, "extra": {}}
    for n, (b, x) in rec.items():
        for r in (b, x):
            assert r["A1 direct"] == ref["A1 direct"] and r["E2"] == ref["E2"], f"another Phi or delta psi: {n}"
            assert (r.get("extra") or 0) == n, n
            assert tuple(r["others"]) == (tuple(others) if others else ("3/5", "2")), n
        assert x["raise"] == raise_ and x["cap"] == 3 + raise_ and (x.get("amax", 1), x.get("cmax", 1)) == (amax, cmax), n
        gb, gx = pg.gaps(b), pg.gaps(x)
        out["channels"][n] = (b["channels"], x["channels"])
        out["cap"][n] = {p: {"gap difference": gx[p] - gb[p],
                             "k dT": pg._at(lr.offset_pair(pg.view(x, p, p), pg.view(b, p, p), p)["points"], k)}
                         for p in ("B", "A", "Q")}
    for n in rec:
        if n - 1 in rec:
            st = {}
            for p in ("B", "A", "Q"):
                old = pg._at(lr.offset_pair(pg.view(rec[n][0], p, p), pg.view(rec[n - 1][0], p, p), p)["points"], k)
                new = pg._at(lr.offset_pair(pg.view(rec[n][1], p, p), pg.view(rec[n - 1][1], p, p), p)["points"], k)
                st[p] = {"old": old, "new": new, "ratio": new / old}
            out["extra"][n] = st
    return out


def print_cap_step(ladder="r2xa", raise_=1, top=1, others=None, amax=1, cmax=1):
    v = cap_step(ladder, raise_, top, others, amax=amax, cmax=cmax)
    f0, f1 = (mp.mpf(f) for f in pg.FACTORS)
    print(f"W3c run 93: P_pwf of 2³P at omega 4 on {ladder}: the steep pairs' total degree <= 3 + {raise_} (chan_for: "
          f"<= 3), a <= {amax}, c <= {cmax} (chan_for: 1, 1), steep pairs' other electron {others or ('3/5', '2')}, "
          f"with zero to {top} extra powers, same Phi and "
          "delta psi (NOTES.md section 109). k dT at k = 1e4; Delta I1 over [0, 1e4] estimated as k dT x "
          f"{pg.FACTORS[0]} to {pg.FACTORS[1]} (the dense steps' factors so far). Estimates on finite bases.", flush=True)
    for n, w in v["cap"].items():
        print(f"  cap step at extra{n} (channels {v['channels'][n][0]} -> {v['channels'][n][1]}):", flush=True)
        for p, label in (("B", "delta psi (B)"), ("A", "delta psi (A)"), ("Q", "Q")):
            y = w[p]["k dT"]
            print(f"    {label}: k dT {mp.nstr(y, 5)}, gap difference {mp.nstr(w[p]['gap difference'], 5)}, Delta I1 "
                  f"about {mp.nstr(y * f0, 4)} to {mp.nstr(y * f1, 4)}", flush=True)
    for n, st in v["extra"].items():
        print(f"  extra step extra{n - 1} -> extra{n}, k dT at 1e4, chan_for's cap -> cap+{raise_}:", flush=True)
        for p, label in (("B", "delta psi (B)"), ("A", "delta psi (A)"), ("Q", "Q")):
            print(f"    {label}: {mp.nstr(st[p]['old'], 5)} -> {mp.nstr(st[p]['new'], 5)} (ratio "
                  f"{mp.nstr(st[p]['ratio'], 4)})", flush=True)


def channel_rows(omega, ladder, workers=2, ks=("0", "10000"), extra=0, others=None, dladder="r4", deg=3, max_c=1):
    """he_2p_pwf.rows' delta psi (B) and Q parts channel by channel (the channels are independent: T = sum_L of each
    channel's term, with ³S's 2³S pole deflated as there), on he_2p_pk_approx.Channels, at the nodes ks, with each
    channel's basis limit -2 sgn W_L u^T S^-1 b/N. The same steps and formulas as he_2p_pwf.rows (form (A) left out);
    `chanstep` checks the channels' sums against he_2p_pwf_gap_rows.json's stored totals of the same basis."""
    import time

    import flint

    import he_2p_pk_approx as pka
    dp, ea = pw.dp, pw.ea
    pg.install()
    mp.mp.dps = ea.DPS
    if others:
        C.chan_for.__defaults__ = (0, (), tuple(others))
    t0 = time.time()
    st = dp.State(omega)
    fb = dp.phi_basis(omega) + dp.steep_set(dladder, deg, max_c=max_c)
    raw = dp.raw_source(fb, st, workers)
    sol = dp.solve(fb, st, raw)
    t1 = time.time()
    steep = pw.LADDERS[ladder]
    ch = pka.Channels(omega, prec=pw.PREC, extra=extra, steep=steep)
    chan = C.chan_for(omega, pw.SETS, extra, steep=steep)
    t2 = time.time()
    pair = (st.vec.V[1], st.vec.V[2])
    qv = pw.q_vectors(chan, pair, pw.QMON, workers=workers)
    qav, _, _ = pw.closed_q(st)
    t3 = time.time()
    out = {"omega": omega, "ladder": ladder, "others": list(C.chan_for.__defaults__[2]), "extra": extra,
           "dpsi": f"{dladder}, deg {deg}, max_c {max_c}", "channels": {L: len(b) for L, b in chan.items()},
           "E2": {"B": dp.fmt(sol["E2"], 16)}, "<Q>": mp.nstr(qav, 20), "approx": True}
    sgn = {"B": 1, "Q": -1}
    with ch._ctx():
        N = ch.N
        src = {}
        for L, basis in chan.items():
            Bv = flint.arb_mat(C.source_matrix(L, basis, fb, "vel"))
            b = ch.data[L]["b"]
            src[L] = {"B": Bv * flint.arb_mat([[v] for v in sol["c"]]),
                      "Q": flint.arb_mat([[flint.arb(mp.nstr(v, ea.DPS + 5))] for v in qv[L]])
                      - flint.arb(mp.nstr(qav, ea.DPS + 5)) * b}
        d = ch.data["S"]
        s_dot = {p: (d["s"].transpose() * src["S"][p])[0, 0] for p in sgn}
        perp = {p: src["S"][p] - d["Ss"] * s_dot[p] for p in sgn}
        WS = flint.arb(C.WEIGHTS["S"])
        resid = {p: 2 * sgn[p] * WS * s_dot[p] * d["c"] / N for p in sgn}
        out["k0"] = ch.k0.mid().str(20, radius=False)
        out["residue"] = {p: v.mid().str(16, radius=False) for p, v in resid.items()}
        lim = {}
        for L in chan:
            e = ch.data[L]
            y = e["S"].solve(e["b"], algorithm="approx")
            lim[L] = {p: (-2 * sgn[p] * flint.arb(C.WEIGHTS[L]) * (src[L][p].transpose() * y)[0, 0] / N).mid().str(
                16, radius=False) for p in sgn}
        out["limit"] = lim
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            M = d["H"] - (ch.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
            y = M.solve(d["bperp"], algorithm="approx")
            row = {"S": {p: resid[p] / (ch.k0 - k) - 2 * sgn[p] * WS * (perp[p].transpose() * y)[0, 0] / N for p in sgn}}
            for L in ("Pe", "De"):
                e = ch.data[L]
                y = (e["H"] - (ch.E - k) * e["S"]).solve(e["b"], algorithm="approx")
                row[L] = {p: -2 * sgn[p] * flint.arb(C.WEIGHTS[L]) * (src[L][p].transpose() * y)[0, 0] / N for p in sgn}
            entry = {"k": kstr, **{L: {p: v.mid().str(20, radius=False) for p, v in r.items()} for L, r in row.items()}}
            table.append(entry)
            print(f"  k {kstr:>7}: " + "  ".join(f"{L}: T_d (B) {mp.nstr(mp.mpf(entry[L]['B']), 12)}, T_Q "
                                                  f"{mp.nstr(mp.mpf(entry[L]['Q']), 12)}" for L in row), flush=True)
        out["rows"] = table
    out["seconds"] = dict(dpsi=round(t1 - t0), channels=round(t2 - t1), q=round(t3 - t2), rows=round(time.time() - t3))
    print(f"channel rows omega {omega}, ladder {ladder} {out['channels']}, extra {extra}: limits {lim}; seconds "
          f"{out['seconds']}", flush=True)
    return out


def chan_key(omega, ladder, extra=0, others=None):
    return f"channels {omega} {ladder}" + (f" extra{extra}" if extra else "") + (f" others {','.join(others)}" if others else "")


def chan_step(ladder="r2xa", top=1, k="10000"):
    """For each extraN (N <= top) with "channels 4 LADDER[ extraN]" stored here: each channel's T_d (B) and T_Q at k and
    their sums against he_2p_pwf_gap_rows.json's "4 LADDER[ extraN]" totals (B, Q) at k and its limits; then the extra
    step extra(N-1) -> extraN at k per channel (k dT) and per channel's limit (the gap difference, since A1's direct
    values do not change with the basis), with each channel's share of the total step."""
    mp.mp.dps = 30
    g = json.load(open(pg.OUT))
    c = json.load(open(OUT))
    per, check = {}, {}
    for n in range(top + 1):
        key = chan_key(4, ladder, n)
        tot = g.get(f"4 {ladder}" + (f" extra{n}" if n else ""))
        if key not in c or tot is None:
            continue
        r = c[key]
        assert r["E2"]["B"] == tot["E2"]["B"] and (r.get("extra") or 0) == n == (tot.get("extra") or 0), n
        assert r["channels"] == tot["channels"] and r["<Q>"] == tot["<Q>"], n
        row = next(e for e in r["rows"] if e["k"] == k)
        trow = next(e for e in tot["rows"] if e["k"] == k)
        per[n] = {L: {p: mp.mpf(row[L][p]) for p in ("B", "Q")} for L in ("S", "Pe", "De")}
        per[n]["limit"] = {L: {p: mp.mpf(r["limit"][L][p]) for p in ("B", "Q")} for L in ("S", "Pe", "De")}
        check[n] = {p: (sum(per[n][L][p] for L in ("S", "Pe", "De")) - mp.mpf(trow[p]),
                        sum(per[n]["limit"][L][p] for L in ("S", "Pe", "De")) - mp.mpf(tot["limit"][p])) for p in ("B", "Q")}
    steps = {}
    kk = mp.mpf(k)
    for n in per:
        if n - 1 in per:
            st = {}
            for p in ("B", "Q"):
                d = {L: kk * (per[n][L][p] - per[n - 1][L][p]) for L in ("S", "Pe", "De")}
                gd = {L: per[n]["limit"][L][p] - per[n - 1]["limit"][L][p] for L in ("S", "Pe", "De")}
                tot = sum(d.values())
                st[p] = {"k dT": d, "share": {L: v / tot for L, v in d.items()}, "total": tot, "gap difference": gd}
            steps[n] = st
    return {"per": per, "check": check, "steps": steps}


def print_chan_step(ladder="r2xa", top=1):
    v = chan_step(ladder, top)
    print(f"W3c run 93: P_pwf of 2³P at omega 4 on {ladder} channel by channel (³S with the 2³S pole deflated, ³Pᵉ, ³Dᵉ; "
          "weights included), delta psi (B) and Q, at k = 1e4 (NOTES.md section 109). Estimates on finite bases.", flush=True)
    for n, ck in v["check"].items():
        print(f"  extra{n}: sum over channels - stored total at 1e4: B {mp.nstr(ck['B'][0], 3)}, Q {mp.nstr(ck['Q'][0], 3)}; "
              f"limits: B {mp.nstr(ck['B'][1], 3)}, Q {mp.nstr(ck['Q'][1], 3)}", flush=True)
    for n, st in v["steps"].items():
        print(f"  extra step extra{n - 1} -> extra{n}:", flush=True)
        for p, label in (("B", "delta psi (B)"), ("Q", "Q")):
            w = st[p]
            print(f"    {label}: total k dT {mp.nstr(w['total'], 5)}; " + "; ".join(
                f"{L} {mp.nstr(w['k dT'][L], 5)} (share {mp.nstr(w['share'][L], 3)}, its limit's step "
                f"{mp.nstr(w['gap difference'][L], 4)})" for L in ("S", "Pe", "De")), flush=True)


def main(argv):
    if argv and argv[0] == "chanrows":       # chanrows LADDER OMEGA WORKERS [extraN] [others=...]
        extra, others, _, _ = _words(argv[4:])
        r = channel_rows(int(argv[2]), argv[1], int(argv[3]), extra=extra, others=others)
        store(chan_key(int(argv[2]), argv[1], extra, others), r)
        return
    if argv and argv[0] == "chanstep":
        print_chan_step(argv[1] if len(argv) > 1 else "r2xa", int(argv[2]) if len(argv) > 2 else 1)
        return
    if not argv or argv[0] == "capstep":
        a = argv[1:]
        print_cap_step(a[0] if a else "r2xa", int(a[1]) if len(a) > 1 else 1, int(a[2]) if len(a) > 2 else 1,
                       tuple(a[3].split(",")) if len(a) > 3 and a[3] != "-" else None,
                       int(a[4]) if len(a) > 4 else 1, int(a[5]) if len(a) > 5 else 1)
        return
    if argv[0] == "sizes":
        extra, others, amax, cmax = _words(argv[4:])
        old, new = sizes(argv[1], int(argv[2]), int(argv[3]), extra, others, amax, cmax)
        print(f"channels on chan_for {old}, on chan_for_cap (+{argv[3]}) {new}")
        return
    if argv[0] == "build":
        build(argv[1], int(argv[2]), int(argv[3]), int(argv[4]), tuple(argv[5:]))
        return
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
