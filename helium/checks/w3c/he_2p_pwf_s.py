"""W3c (blind checker), run 94: P_pwf of 2³P in the ³S channel alone, on chan_for's ³S basis with chosen functions added
(NOTES.md section 110). Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or
a published value. No integral over k, no value of E_L1, no QED number.

Section 109 found that the slow extra-power steps of P_pwf below k = 1e4 sit in the ³S channel (96 %), as a step of
that channel's own basis limit. The channels are independent (T = sum over L of each channel's term), so the ³S term
can be built alone, at a fraction of a full build's cost, and its basis varied. This file does that for one Phi and one
delta psi (he_2p_dpsi on the shared basis plus steep set r4, deg 3, max_c 1, as he_2p_pwf.rows and
he_2p_pwf_cap.channel_rows), with one ³S basis per variant:

  base           chan_for's ³S basis (extra 0); must equal he_2p_pwf_cap_rows.json's "channels 4 LADDER" ³S rows
  extraN         chan_for's ³S basis with N extra powers on Phi's own sets (extra1 must equal "channels 4 LADDER extra1")
  top:A,B        base plus the functions of total degree omega + 3 of the one set (A, B) (half of an extra power)
  set:A,B@D      base plus the full set (A, B) up to total degree D (D defaults to omega + 2, as Phi's own sets in ³S)
  steepcC        base plus the steep pairs' functions with c = C >= 2 (a <= 1 as chan_for, total degree <= omega - 1,
                 or <= C if C is larger): steepc2 adds (a, b, c) = (0, 0, 2), (0, 1, 2), (1, 0, 2) per pair at omega 4,
                 steepc3 adds (0, 0, 3) and steepc4 (0, 0, 4)
  steepa2        base plus the steep pairs' functions with the steep electron's power a = 2 (c <= 1, degree <= omega - 1)
  capR[:C]       (run 95) base plus the steep pairs' functions of total degree omega to omega - 1 + R with a <= 1 and
                 c <= C (default 1): he_2p_pwf_cap's degree-cap step (RAISE R) in ³S alone; steepc2+cap1:2 is
                 chan_for_cap's ³S basis at RAISE 1, CMAX 2 (as a multiset), the cap step on the c = 2 basis

Variants combine with '+', for example extra1+set:3/10,2@7. The 2³S pole of the ³S channel is deflated as in
he_2p_pwf.rows (he_2p_pk_approx.Channels on the variant's basis, which he_2p_channels.chan_for returns while the
channels are built; the original is put back afterwards). Formulas as he_2p_pwf_cap.channel_rows' ³S part: T_u(k) =
sgn_u 2 W_S [(s^T u)(s^T b)/(N (k0 - k)) - u_perp^T M^-1 b_perp/N], M = H - (E - k) S + Ss Ss^T, sgn +1 for delta psi
(B), -1 for Q, and the channel's basis limit lim k T_u = -2 sgn_u W_S u^T S^-1 b/N.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_s.py rows LADDER OMEGA WORKERS [dense] VARIANT [VARIANT ...]
      python helium/checks/w3c/he_2p_pwf_s.py integrals [LADDER]      (Delta I1 below 1e4 from the dense records)
      python helium/checks/w3c/he_2p_pwf_s.py otherstep [LADDER]      (records built with the word others=3/5,2,5/2)
      python helium/checks/w3c/he_2p_pwf_s.py steps [LADDER]          (default r2xa; reads the stored records)
      python helium/checks/w3c/he_2p_pwf_s.py sizes LADDER OMEGA VARIANT [VARIANT ...]
      python helium/checks/w3c/he_2p_pwf_s.py pair LADDER A B [A B ...]    (run 95: variant A against variant B, both
                                                                            stored; Delta I1 too where both are dense)

Run 96 (NOTES.md section 112): in `pair` a name may end in |O1,O2,... for a record built with others=O1,O2,...
(for example "steepc2+cap1:2|3/5,2,5/2"), and a pair stored on the dense nodes only is read from those.
"""
import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_pwf as pw  # noqa: E402  (imports he_2p_dpsi, which sets the paths to R3c's code and helium/wavefunctions)
import he_2p_channels as C  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402

OUT = os.path.join(HERE, "he_2p_pwf_s_rows.json")
CAP = os.path.join(HERE, "he_2p_pwf_cap_rows.json")
KS = ("0", "10", "100", "1000", "10000")
ORIGINAL = C.chan_for


def _pair(text):
    a, b = text.split(",")
    return (Fraction(a), Fraction(b))


def parse(variant):
    """'extra1+set:3/10,2@7+steepc2' -> (extra, [(kind, arg), ...])."""
    extra, adds = 0, []
    for part in variant.split("+"):
        if part == "base":
            continue
        if part.startswith("extra"):
            extra = int(part[5:])
        elif part.startswith("top:"):
            adds.append(("top", _pair(part[4:])))
        elif part.startswith("set:"):
            body, _, deg = part[4:].partition("@")
            adds.append(("set", (_pair(body), int(deg) if deg else None)))
        elif part == "steepa2":
            adds.append((part, None))
        elif part.startswith("cap") and part[3:].partition(":")[0].isdigit():     # run 95: capR or capR:C
            r, _, c = part[3:].partition(":")
            adds.append(("cap", (int(r), int(c) if c else 1)))
        elif part.startswith("steepc") and part[6:].isdigit() and int(part[6:]) >= 2:
            adds.append(("steepc", int(part[6:])))
        else:
            raise SystemExit(f"unknown variant part {part!r}")
    return extra, adds


def s_basis(p_omega, sets, extra, steep, others, adds):
    """chan_for's ³S basis (the original function's, function by function) plus the added functions, in order."""
    basis = list(ORIGINAL(p_omega, sets, extra, steep=steep, others=others)["S"])
    for kind, arg in adds:
        if kind == "top":
            top = p_omega + 3 + extra
            basis += [f for f in C.channel_basis("S", top, [arg]) if f.a + f.b + f.c == top]
        elif kind == "set":
            pair, deg = arg
            basis += C.channel_basis("S", p_omega + 2 + extra if deg is None else deg, [pair])
        elif kind == "steepc":      # the steep pairs' functions with c = C, a <= 1, degree <= max(omega - 1, C)
            for kap in steep:
                for o in others:
                    basis += [f for f in C.channel_basis("S", max(p_omega - 1, arg), [(kap, o)])
                              if f.a <= 1 and f.c == arg]
        elif kind == "cap":         # run 95: the steep pairs' functions of degree omega to omega - 1 + R, a <= 1, c <= C
            raise_, cmax = arg
            for kap in steep:
                for o in others:
                    basis += [f for f in C.channel_basis("S", p_omega - 1 + raise_, [(kap, o)])
                              if f.a <= 1 and f.c <= cmax and f.a + f.b + f.c > p_omega - 1]
        else:                       # steepa2: the steep pairs' functions with the steep electron's power a = 2, c <= 1
            for kap in steep:
                for o in others:
                    basis += [f for f in C.channel_basis("S", p_omega - 1, [(kap, o)]) if f.a == 2 and f.c <= 1]
    # a triplet function and its exchange partner (b, a, c, beta, alpha) are the same function up to sign
    keys = [min((f.a, f.b, f.c, f.alpha, f.beta), (f.b, f.a, f.c, f.beta, f.alpha)) for f in basis]
    assert len(set(keys)) == len(keys), "a function appears twice"
    return basis


class OnlyS:
    """Within the block he_2p_channels.chan_for returns {"S": s_basis(...)} for this variant's additions."""

    def __init__(self, adds, others):
        self.adds, self.others = adds, others

    def __enter__(self):
        adds, others = self.adds, self.others

        def chan_for_s(p_omega, sets, extra=0, steep=(), others_=None):
            return {"S": s_basis(p_omega, sets, extra, steep, others, adds)}
        C.chan_for = chan_for_s
        return self

    def __exit__(self, *exc):
        C.chan_for = ORIGINAL
        return False


def key_of(omega, ladder, variant, dense=False, others=("3/5", "2")):
    return (f"{'Sd' if dense else 'S'} {omega} {ladder} {variant}"
            + ("" if tuple(others) == ("3/5", "2") else f" others {','.join(others)}"))


def store(key, r):
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_pwf_s_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[key] = r
        tmp = f"{OUT}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, OUT)


def rows(omega, ladder, workers, variants, ks=KS, others=("3/5", "2"), dladder="r4", deg=3, max_c=1, dense=False):
    """One delta psi, then for each variant the ³S channel's delta psi (B) and Q terms at ks (he_2p_pwf_gap.KS_DENSE
    if dense, stored under "Sd ..." keys) and its basis limit."""
    if dense:
        ks = pg.KS_DENSE
    import flint

    import he_2p_pk_approx as pka
    dp, ea = pw.dp, pw.ea
    pg.install()
    mp.mp.dps = ea.DPS
    t0 = time.time()
    st = dp.State(omega)
    fb = dp.phi_basis(omega) + dp.steep_set(dladder, deg, max_c=max_c)
    raw = dp.raw_source(fb, st, workers)
    sol = dp.solve(fb, st, raw)
    pair = (st.vec.V[1], st.vec.V[2])
    qav, _, _ = pw.closed_q(st)
    print(f"delta psi on {len(fb)} functions: {round(time.time() - t0)} s", flush=True)
    steep = pw.LADDERS[ladder]
    sgn = {"B": 1, "Q": -1}
    for variant in variants:
        extra, adds = parse(variant)
        t1 = time.time()
        with OnlyS(adds, others):
            ch = pka.Channels(omega, prec=pw.PREC, extra=extra, steep=steep)
            chan = C.chan_for(omega, pw.SETS, extra, steep=steep)
        assert C.chan_for is ORIGINAL
        assert list(chan) == ["S"] and ch.data["S"]["n"] == len(chan["S"])
        t2 = time.time()
        qv = pw.q_vectors(chan, pair, pw.QMON, workers=workers)
        t3 = time.time()
        out = {"omega": omega, "ladder": ladder, "variant": variant, "extra": extra, "others": list(others),
               "dpsi": f"{dladder}, deg {deg}, max_c {max_c}", "N_dpsi": len(fb), "S": len(chan["S"]),
               "E2": {"B": dp.fmt(sol["E2"], 16)}, "<Q>": mp.nstr(qav, 20), "approx": True}
        with ch._ctx():
            N = ch.N
            basis = chan["S"]
            d = ch.data["S"]
            Bv = flint.arb_mat(C.source_matrix("S", basis, fb, "vel"))
            src = {"B": Bv * flint.arb_mat([[v] for v in sol["c"]]),
                   "Q": flint.arb_mat([[flint.arb(mp.nstr(v, ea.DPS + 5))] for v in qv["S"]])
                   - flint.arb(mp.nstr(qav, ea.DPS + 5)) * d["b"]}
            s_dot = {p: (d["s"].transpose() * src[p])[0, 0] for p in sgn}
            perp = {p: src[p] - d["Ss"] * s_dot[p] for p in sgn}
            WS = flint.arb(C.WEIGHTS["S"])
            resid = {p: 2 * sgn[p] * WS * s_dot[p] * d["c"] / N for p in sgn}
            out["k0"] = ch.k0.mid().str(20, radius=False)
            out["Es"] = d["Es"].mid().str(20, radius=False)
            out["residue"] = {p: v.mid().str(16, radius=False) for p, v in resid.items()}
            y = d["S"].solve(d["b"], algorithm="approx")
            out["limit"] = {p: (-2 * sgn[p] * WS * (src[p].transpose() * y)[0, 0] / N).mid().str(16, radius=False)
                            for p in sgn}
            table = []
            for kstr in ks:
                k = flint.arb(kstr)
                M = d["H"] - (ch.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
                y = M.solve(d["bperp"], algorithm="approx")
                row = {p: resid[p] / (ch.k0 - k) - 2 * sgn[p] * WS * (perp[p].transpose() * y)[0, 0] / N for p in sgn}
                table.append({"k": kstr, "S": {p: v.mid().str(20, radius=False) for p, v in row.items()}})
            out["rows"] = table
        out["seconds"] = dict(channel=round(t2 - t1), q=round(t3 - t2), rows=round(time.time() - t3))
        store(key_of(omega, ladder, variant, dense, others), out)
        print(f"{variant}: ³S {out['S']} functions, Es {mp.nstr(mp.mpf(out['Es']), 15)}, limit {out['limit']}, at 1e4 "
              f"{table[-1]['S']}; seconds {out['seconds']}", flush=True)


def split(variant):
    """(extra, the other parts joined by '+')."""
    parts = [x for x in variant.split("+") if x != "base"]
    extra = next((int(x[5:]) for x in parts if x.startswith("extra")), 0)
    return extra, "+".join(x for x in parts if not x.startswith("extra"))


def name(extra, rest):
    head = f"extra{extra}" if extra else ""
    return "+".join(x for x in (head, rest) if x) or "base"


def _diff(r, b):
    rb = {e["k"]: e["S"] for e in b["rows"]}
    out = {"rows": {}, "added": r["S"] - b["S"]}
    for e in r["rows"]:
        if e["k"] in rb:
            kk = mp.mpf(e["k"])
            out["rows"][e["k"]] = {p: kk * (mp.mpf(e["S"][p]) - mp.mpf(rb[e["k"]][p])) for p in ("B", "Q")}
    out["limit"] = {p: mp.mpf(r["limit"][p]) - mp.mpf(b["limit"][p]) for p in ("B", "Q")}
    return out


def steps(ladder="r2xa", omega=4):
    """base and extraN against he_2p_pwf_cap_rows.json's channel records of the same basis ("check"); each variant's
    addition at its own extra against the plain extraN ("add"); and the extra step extra(N-1) -> extraN on every basis
    where both are stored ("extra"), with its ratio to the plain extra step at the same k. k dT = k (T - T_ref) at the
    stored nodes; the limit's step is the channel's basis limit's difference."""
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    cap = json.load(open(CAP)) if os.path.exists(CAP) else {}
    recs = {r["variant"]: r for key, r in allr.items() if key.startswith(f"S {omega} {ladder} ")
            and tuple(r["others"]) == ("3/5", "2")}
    ref0 = recs.get("base")
    out = {"check": {}, "add": {}, "extra": {}}
    for v, r in recs.items():
        if ref0 is not None:
            assert r["E2"] == ref0["E2"] and r["<Q>"] == ref0["<Q>"] and r["dpsi"] == ref0["dpsi"], v
        extra, rest = split(v)
        if not rest:
            ck = cap.get(f"channels {omega} {ladder}" + (f" extra{extra}" if extra else ""))
            if ck:
                assert ck["E2"]["B"] == r["E2"]["B"] and ck["<Q>"] == r["<Q>"] and ck["channels"]["S"] == r["S"], v
                rk = {e["k"]: e["S"] for e in r["rows"]}
                diff = {e["k"]: {p: mp.mpf(rk[e["k"]][p]) - mp.mpf(e["S"][p]) for p in ("B", "Q")}
                        for e in ck["rows"] if e["k"] in rk}
                diff["limit"] = {p: mp.mpf(r["limit"][p]) - mp.mpf(ck["limit"]["S"][p]) for p in ("B", "Q")}
                out["check"][v] = diff
        elif name(extra, "") in recs:
            out["add"][v] = dict(_diff(r, recs[name(extra, "")]), against=name(extra, ""))
        if extra and name(extra - 1, rest) in recs:
            d = _diff(r, recs[name(extra - 1, rest)])
            d["against"] = name(extra - 1, rest)
            if rest and name(extra, "") in recs and name(extra - 1, "") in recs:
                plain = _diff(recs[name(extra, "")], recs[name(extra - 1, "")])
                d["ratio"] = {kk: {p: x[p] / plain["rows"][kk][p] for p in ("B", "Q")}
                              for kk, x in d["rows"].items() if kk != "0" and kk in plain["rows"]}
            out["extra"][v] = d
    return out


def print_steps(ladder="r2xa"):
    v = steps(ladder)
    print(f"W3c run 94: P_pwf of 2³P, the ³S channel alone (2³S pole deflated, weight 1/3 included) at omega 4 on {ladder}, "
          "delta psi (B) and Q (NOTES.md section 110). k dT = k (T - T_ref) at the stored nodes, and the channel's "
          "limit's step. Estimates on finite bases.", flush=True)
    for nm, d in v["check"].items():
        print(f"  check {nm} against the stored channel record: " + "; ".join(
            f"{k}: B {mp.nstr(x['B'], 3)}, Q {mp.nstr(x['Q'], 3)}" for k, x in d.items()), flush=True)
    for title, part in (("addition", "add"), ("extra step", "extra")):
        for nm, st in v[part].items():
            print(f"  {title} {nm} against {st['against']} (+{st['added']} functions): limit's step B "
                  f"{mp.nstr(st['limit']['B'], 5)}, Q {mp.nstr(st['limit']['Q'], 5)}", flush=True)
            print("    k dT: " + "; ".join(f"k {k}: B {mp.nstr(x['B'], 4)}, Q {mp.nstr(x['Q'], 4)}"
                                           for k, x in st["rows"].items() if k != "0"), flush=True)
            if "ratio" in st:
                print("    ratio to the plain extra step: " + "; ".join(
                    f"k {k}: B {mp.nstr(x['B'], 3)}, Q {mp.nstr(x['Q'], 3)}" for k, x in st["ratio"].items()),
                      flush=True)


def integrals(ladder="r2xa", omega=4, kmax=10000):
    """From the dense records ("Sd ..."): each pair's step (addition against the plain extraN, extra step on each basis)
    as Delta I1 over [0, kmax], the trapezoid integral of k dT on he_2p_pwf_gap.KS_DENSE (the integrand of I1 is k P), per
    part, and its factor Delta I1 / (k dT at 1e4)."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    recs = {r["variant"]: r for key, r in allr.items() if key.startswith(f"Sd {omega} {ladder} ")
            and tuple(r["others"]) == ("3/5", "2")}
    pairs = []
    for v in recs:
        extra, rest = split(v)
        if rest and name(extra, "") in recs:
            pairs.append((v, name(extra, "")))
        if extra and name(extra - 1, rest) in recs:
            pairs.append((v, name(extra - 1, rest)))
    out = {}
    for a, b in pairs:
        ra, rb = recs[a], recs[b]
        assert ra["E2"] == rb["E2"] and ra["<Q>"] == rb["<Q>"], (a, b)
        kb = {e["k"]: e["S"] for e in rb["rows"]}
        w = {}
        for p in ("B", "Q"):
            pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * (mp.mpf(e["S"][p]) - mp.mpf(kb[e["k"]][p]))) for e in ra["rows"]
                   if e["k"] in kb]
            i1 = lr.trapezoid([(k, y) for k, y in pts if k <= kmax])
            at = next(y for k, y in pts if k == kmax)
            w[p] = {"I1": i1, "k dT at 1e4": at, "factor": i1 / at}
        out[(a, b)] = w
    return out


def print_integrals(ladder="r2xa"):
    v = integrals(ladder)
    print(f"W3c run 94: P_pwf of 2³P, the ³S channel alone at omega 4 on {ladder}, dense nodes: each step's Delta I1 over "
          "[0, 1e4] (trapezoid of k dT on he_2p_pwf_gap.KS_DENSE) and its factor Delta I1 / (k dT at 1e4) (NOTES.md "
          "section 110). Estimates on finite bases.", flush=True)
    for (a, b), w in v.items():
        print(f"  {a} against {b}: " + "; ".join(
            f"{p} Delta I1 {mp.nstr(w[p]['I1'], 5)} (k dT at 1e4 {mp.nstr(w[p]['k dT at 1e4'], 5)}, factor "
            f"{mp.nstr(w[p]['factor'], 5)})" for p in ("B", "Q")) + f"; sum {mp.nstr(w['B']['I1'] + w['Q']['I1'], 5)}",
              flush=True)


def other_step(ladder="r2xa", omega=4, others=("3/5", "2", "5/2")):
    """The steep pairs' partner set widened to `others` (section 108's step, here in ³S alone) on each variant stored
    with both partner sets: k dT at the stored nodes and the limit's step."""
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    out = {}
    for key, r in allr.items():
        if key.startswith(f"S {omega} {ladder} ") and tuple(r["others"]) == tuple(others):
            b = allr.get(key_of(omega, ladder, r["variant"]))
            if b is not None:
                assert b["E2"] == r["E2"] and b["<Q>"] == r["<Q>"], key
                out[r["variant"]] = _diff(r, b)
    return out


def print_other_step(ladder="r2xa"):
    v = other_step(ladder)
    print(f"W3c run 94: P_pwf of 2³P, the ³S channel alone at omega 4 on {ladder}: the steep pairs' partners 3/5, 2 -> "
          "3/5, 2, 5/2 on each basis (section 108's step in ³S; NOTES.md section 110). k dT at the stored nodes. "
          "Estimates on finite bases.", flush=True)
    for nm, st in v.items():
        print(f"  on {nm} (+{st['added']} functions): limit's step B {mp.nstr(st['limit']['B'], 5)}, Q "
              f"{mp.nstr(st['limit']['Q'], 5)}; k dT: " + "; ".join(
                  f"k {k}: B {mp.nstr(x['B'], 4)}, Q {mp.nstr(x['Q'], 4)}" for k, x in st["rows"].items() if k != "0"),
              flush=True)


def _rec(allr, omega, ladder, name, dense=False):
    """Run 96: the stored record of a pair reader's name, VARIANT or VARIANT|O1,O2,... (the steep pairs' partners, as
    the word others= of `rows`; default 3/5, 2), or None."""
    variant, _, oth = name.partition("|")
    return allr.get(key_of(omega, ladder, variant, dense, tuple(oth.split(",")) if oth else ("3/5", "2")))


def pairs(ladder, wanted, omega=4, kmax=10000):
    """Run 95: for each (A, B) of stored variants (others 3/5, 2): A against B as k dT at the stored nodes and the
    limit's step (_diff), and, where both are stored on the dense nodes too, Delta I1 over [0, kmax] by the trapezoid
    of k dT (as `integrals`)."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    out = {}
    for a, b in wanted:
        ra, rb = _rec(allr, omega, ladder, a), _rec(allr, omega, ladder, b)
        da, db = _rec(allr, omega, ladder, a, True), _rec(allr, omega, ladder, b, True)
        if ra is None or rb is None:        # run 96: a pair stored on the dense nodes only
            ra, rb = da, db
        assert ra["E2"] == rb["E2"] and ra["<Q>"] == rb["<Q>"] and ra["dpsi"] == rb["dpsi"], (a, b)
        d = _diff(ra, rb)
        if da is not None and db is not None:
            kb = {e["k"]: e["S"] for e in db["rows"]}
            d["I1"] = {}
            for p in ("B", "Q"):
                pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * (mp.mpf(e["S"][p]) - mp.mpf(kb[e["k"]][p])))
                       for e in da["rows"] if e["k"] in kb]
                d["I1"][p] = lr.trapezoid([(k, y) for k, y in pts if k <= kmax])
        out[(a, b)] = d
    return out


def print_pairs(ladder, wanted):
    v = pairs(ladder, wanted)
    print(f"W3c run 95: P_pwf of 2³P, the ³S channel alone at omega 4 on {ladder}: chosen pairs of stored bases, A "
          "against B (NOTES.md section 111). k dT = k (T_A - T_B) at the stored nodes, the limit's step, and Delta I1 "
          "below 1e4 where both are dense. Estimates on finite bases.", flush=True)
    for (a, b), st in v.items():
        print(f"  {a} against {b} (+{st['added']} functions): limit's step B {mp.nstr(st['limit']['B'], 5)}, Q "
              f"{mp.nstr(st['limit']['Q'], 5)}; k dT: " + "; ".join(
                  f"k {k}: B {mp.nstr(x['B'], 4)}, Q {mp.nstr(x['Q'], 4)}" for k, x in st["rows"].items() if k != "0")
              + (f"; Delta I1 below 1e4: B {mp.nstr(st['I1']['B'], 5)}, Q {mp.nstr(st['I1']['Q'], 5)}"
                 if "I1" in st else ""), flush=True)


def main(argv):
    if argv and argv[0] == "rows":
        words = argv[4:]
        dense = "dense" in words
        others = next((tuple(w[7:].split(",")) for w in words if w.startswith("others=")), ("3/5", "2"))
        variants = [w for w in words if w != "dense" and not w.startswith("others=")]
        rows(int(argv[2]), argv[1], int(argv[3]), variants, dense=dense, others=others)
        return
    if argv and argv[0] == "pair":
        print_pairs(argv[1], list(zip(argv[2::2], argv[3::2])))
        return
    if argv and argv[0] == "otherstep":
        print_other_step(argv[1] if len(argv) > 1 else "r2xa")
        return
    if argv and argv[0] == "integrals":
        print_integrals(argv[1] if len(argv) > 1 else "r2xa")
        return
    if argv and argv[0] == "sizes":
        pg.install()
        from states import STATE_SETUPS
        sets = STATE_SETUPS["2^3P"]["sets"]
        for variant in argv[3:]:
            extra, adds = parse(variant)
            n = len(s_basis(int(argv[2]), sets, extra, pw.LADDERS[argv[1]], ("3/5", "2"), adds))
            print(f"{variant}: ³S {n} functions")
        return
    if not argv or argv[0] == "steps":
        print_steps(argv[1] if len(argv) > 1 else "r2xa")
        return
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
