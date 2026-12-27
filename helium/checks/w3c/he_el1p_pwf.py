"""W3c run 117: P_pwf's rows of 2³P (T_A, the delta psi part in forms (B) and (A), and T_Q, the Q part) with Phi's
omega decoupled from the channel bases' (rule HE2P-E1's draft, NOTES.md section 133 item 4), A DRAFT. Blind to the
lead (section 0). Estimates on finite bases; nothing is compared with the lead's or a published value. No value of
E_L1, no QED number.

Why. he_2p_pwf.rows(omega, ...) builds Phi (dp.State(omega)), delta psi's basis (dp.phi_basis(omega) plus the steep set)
and the channels (he_2p_pk.Channels(omega, ...), which solves Phi again by states.solve_state, and
he_2p_channels.chan_for(omega, ...)) at one omega, as P_ver's code did before section 130. This file splits it as
he_el1p_pver.py split P_ver's:

  channel(omega_ch, ladder, extra)   the three channel bases (chan_for at omega_ch), H and S exact and in arb, and in 3S
        the 2³S state s (he_2p_pk.Channels' route: solver.lowest_eigenvalue, then two inverse-iteration ball solves),
        E_s and S s: Phi-independent, built once;
  phi(omega_Phi, dladder, deg, max_c)   Phi (dp.State), delta psi's basis and its two solutions, and Phi by
        states.solve_state (E, N and the coefficients the channel sources use);
  attach(ch, ph)   the Q part's sources (q_vectors), then <Q>, T_Q(0)'s closed form and A1's parts on Phi (in
        he_2p_pwf.rows's order), Phi's sources b on the channel bases, delta psi's and Q's sources u, and in 3S c,
        b_perp, k0 and the residues, with the basis limit lim k T_u;
  rows(ch, ph, ks)   he_2p_pwf.rows's record (its fields and rows) for Phi on these channels,

with every operation in he_2p_pwf.rows's and he_2p_pk.Channels's order, so that for omega_Phi = omega_ch the record
equals he_2p_pwf.rows's to every stored digit (checked on tiny bases in tests/test_w3c_el1p_pwf.py). Only the ball
route of he_2p_pk.Channels (approx=False) and others=None are taken; check (a) is at check_k as there.

Run:  python helium/checks/w3c/he_el1p_pwf.py check     (the coupled case on tiny omega 2 bases against he_2p_pwf.rows;
                                                         output he_el1p_pwf_check_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_pwf.py gaps OMEGA_CH LADDER OMEGAS_PHI [EXTRA [WORKERS]]
          (run 117, after the first push: the basis gaps lim k T_u - A1 direct_u of P_pwf's parts for several Phi on
          one channel build, no node solve; records he_el1p_pwf_gaps.json; NOTES.md section 133's last bullet)
      python helium/checks/w3c/he_el1p_pwf.py gaps_read   (their table; output he_el1p_pwf_gaps_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_pwf.py stored    (the coupled case on the channel bases of run
          81's stored record '4 d4' of he_2p_pwf_gap_rows.json, against it; a few minutes on 2 workers; output
          he_el1p_pwf_stored_output.txt)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

SGN = {"B": 1, "A": 1, "Q": -1}


def _pw():
    import he_2p_pwf as pw
    return pw, pw.dp, pw.C, pw.ea


def channel(omega_ch, ladder="r4", extra=0, prec=None, bases=None):
    """The channels' Phi-independent data: bases, H and S, and in 3S the 2³S state (he_2p_pk.Channels' steps)."""
    from solver import lowest_eigenvalue
    pw, dp, C, ea = _pw()
    prec = pw.PREC if prec is None else prec
    mp.mp.dps = ea.DPS
    t0 = time.time()
    steep = pw.LADDERS[ladder]
    chan = bases if bases is not None else C.chan_for(omega_ch, pw.SETS, extra, steep=steep)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        data, exact = {}, {}
        for L, basis in chan.items():
            H, S = C.channel_matrices(L, basis)
            exact[L] = (H, S)
            data[L] = dict(n=len(basis), H=flint.arb_mat(H), S=flint.arb_mat(S))
        d = data["S"]
        Es, u = lowest_eigenvalue(exact["S"][0], exact["S"][1], Fraction(-2176, 1000), prec=prec)
        nrm = (u.transpose() * d["S"] * u)[0, 0]
        s = u * (1 / nrm.sqrt())
        for _ in range(2):      # he_2p_pk.Channels' two inverse-iteration steps, midpoints kept
            rho = (s.transpose() * d["H"] * s)[0, 0] - flint.arb("1e-35")
            z = (d["H"] - rho * d["S"]).solve(d["S"] * s)
            s = z * (1 / (z.transpose() * d["S"] * z)[0, 0].sqrt())
            s = flint.arb_mat([[s[i, 0].mid()] for i in range(s.nrows())])
            s = s * (1 / (s.transpose() * d["S"] * s)[0, 0].sqrt())
        Es = (s.transpose() * d["H"] * s)[0, 0]
        d["s"], d["Es"] = s, Es
        d["Ss"] = d["S"] * s
    finally:
        flint.ctx.prec = old
    return {"omega_ch": omega_ch, "ladder": ladder, "extra": extra, "chan": chan, "data": data, "prec": prec,
            "seconds": round(time.time() - t0)}


def phi(omega_phi, dladder="r4", deg=3, max_c=1, workers=1, prec=None):
    """Phi(omega_Phi) and delta psi as he_2p_pwf.rows makes them, and Phi by states.solve_state (he_2p_pk.Channels)."""
    from states import solve_state
    pw, dp, C, ea = _pw()
    prec = pw.PREC if prec is None else prec
    mp.mp.dps = ea.DPS
    t0 = time.time()
    st = dp.State(omega_phi)
    fb = dp.phi_basis(omega_phi) + dp.steep_set(dladder, deg, max_c=max_c)
    raw = dp.raw_source(fb, st, workers)
    sh = dp.a_shift(fb, st, workers)
    sol = {"B": dp.solve(fb, st, raw), "A": dp.solve(fb, st, raw, [v[1] for v in sh])}
    st2 = solve_state("2^3P", omega_phi, prec=prec)
    return {"omega_phi": omega_phi, "st": st, "fb": fb, "sol": sol, "st2": st2,
            "dpsi": f"{dladder}, deg {deg}, max_c {max_c}", "prec": prec, "seconds": round(time.time() - t0)}


def attach(ch, ph, workers=1):
    """Phi's sources on the channels and the 3S pole data (he_2p_pk.Channels' Phi-dependent steps and he_2p_pwf.rows's
    sources), at the channels' precision."""
    pw, dp, C, ea = _pw()
    mp.mp.dps = ea.DPS
    t0 = time.time()
    chan, data, prec = ch["chan"], ch["data"], ch["prec"]
    st, st2, sol = ph["st"], ph["st2"], ph["sol"]
    pair = (st.vec.V[1], st.vec.V[2])
    qv = pw.q_vectors(chan, pair, pw.QMON, workers=workers)
    qav, closed, _ = pw.closed_q(st)         # after q_vectors, as in he_2p_pwf.rows (q_vectors installs H_B's terms)
    a1 = pw.a1_direct(st, ph["fb"], {k: r["c"] for k, r in sol.items()})
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in st2.x])
        N = 6 * st2.s
        E = st2.energy
        e = {L: dict(dat) for L, dat in data.items()}
        for L, basis in chan.items():
            e[L]["b"] = flint.arb_mat(C.source_matrix(L, basis, st2.basis, "vel")) * xa
        d = e["S"]
        k0 = E - d["Es"]
        d["c"] = (d["s"].transpose() * d["b"])[0, 0]
        d["bperp"] = d["b"] - d["Ss"] * d["c"]
        src = {}
        for L, basis in chan.items():
            Bv = flint.arb_mat(C.source_matrix(L, basis, ph["fb"], "vel"))
            b = e[L]["b"]
            u = {k: Bv * flint.arb_mat([[v] for v in r["c"]]) for k, r in sol.items()}
            u["Q"] = (flint.arb_mat([[flint.arb(mp.nstr(v, ea.DPS + 5))] for v in qv[L]])
                      - flint.arb(mp.nstr(qav, ea.DPS + 5)) * b)
            src[L] = u
        s_dot = {k: (d["s"].transpose() * src["S"][k])[0, 0] for k in SGN}
        perp = {k: src["S"][k] - d["Ss"] * s_dot[k] for k in SGN}
        WS = flint.arb(C.WEIGHTS["S"])
        resid = {k: 2 * SGN[k] * WS * s_dot[k] * d["c"] / N for k in SGN}
        lim = {k: flint.arb(0) for k in SGN}
        for L in chan:
            y = e[L]["S"].solve(e[L]["b"], algorithm="approx")
            for k in SGN:
                lim[k] += -2 * SGN[k] * flint.arb(C.WEIGHTS[L]) * (src[L][k].transpose() * y)[0, 0] / N
    finally:
        flint.ctx.prec = old
    return {"e": e, "N": N, "E": E, "k0": k0, "src": src, "perp": perp, "resid": resid, "lim": lim, "WS": WS,
            "qav": qav, "closed": closed, "a1": a1, "seconds": round(time.time() - t0)}


def rows(ch, ph, ks, check_k="1", at=None, workers=1):
    """he_2p_pwf.rows's record for Phi(omega_Phi) on these channels (its fields and rows; check (a) at check_k by ball
    solves)."""
    pw, dp, C, ea = _pw()
    t0 = time.time()
    at = attach(ch, ph, workers) if at is None else at
    chan, prec = ch["chan"], ch["prec"]
    out = {"omega": ph["omega_phi"], "omega_ch": ch["omega_ch"], "ladder": ch["ladder"],
           "others": list(C.chan_for.__defaults__[2]), "dpsi": ph["dpsi"], "N_dpsi": len(ph["fb"]),
           "channels": {L: len(b) for L, b in chan.items()},
           "E2": {k: dp.fmt(r["E2"], 16) for k, r in ph["sol"].items()}, "<Q>": mp.nstr(at["qav"], 20),
           "T_Q(0) closed": mp.nstr(at["closed"], 20), "A1 direct": {k: mp.nstr(v, 16) for k, v in at["a1"].items()}}
    if ch["extra"]:
        out["extra"] = ch["extra"]
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        e, N, E, k0, src, perp, resid, WS = (at[x] for x in ("e", "N", "E", "k0", "src", "perp", "resid", "WS"))
        d = e["S"]
        out["k0"] = k0.mid().str(20, radius=False)
        out["residue"] = {k: v.mid().str(16, radius=False) for k, v in resid.items()}
        out["limit"] = {k: v.mid().str(16, radius=False) for k, v in at["lim"].items()}
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            M = d["H"] - (E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
            y = M.solve(d["bperp"], algorithm="approx")
            row = {k_: resid[k_] / (k0 - k) - 2 * SGN[k_] * WS * (perp[k_].transpose() * y)[0, 0] / N for k_ in SGN}
            for L in ("Pe", "De"):
                f = e[L]
                y = (f["H"] - (E - k) * f["S"]).solve(f["b"], algorithm="approx")
                for k_ in SGN:
                    row[k_] += -2 * SGN[k_] * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
            entry = {"k": kstr, **{k_: v.mid().str(20, radius=False) for k_, v in row.items()}}
            if kstr == check_k:
                plain = {k_: flint.arb(0) for k_ in SGN}
                for L in chan:
                    f = e[L]
                    y = (f["H"] - (E - k) * f["S"]).solve(f["b"])
                    for k_ in SGN:
                        plain[k_] += -2 * SGN[k_] * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
                entry["(a)"] = {k_: (row[k_] - plain[k_]).mid().str(3, radius=False) for k_ in SGN}
            table.append(entry)
        out["rows"] = table
    finally:
        flint.ctx.prec = old
    out["seconds"] = {"channel": ch["seconds"], "phi": ph["seconds"], "attach": at["seconds"],
                      "rows": round(time.time() - t0)}
    return out


FIELDS = ("omega", "ladder", "others", "dpsi", "N_dpsi", "channels", "E2", "<Q>", "T_Q(0) closed", "A1 direct", "k0",
          "residue", "limit", "rows")
TINY = {"S": 12, "Pe": 8, "De": 8}
KS_CHECK = ("0", "0.01", "1", "100", "10000")


class Tiny:
    """Within the block he_2p_channels.chan_for returns the given {L: basis} (the coupled path on chosen bases)."""

    def __init__(self, bases):
        self.bases = bases

    def __enter__(self):
        import he_2p_channels as C
        self.orig = C.chan_for
        bases = self.bases
        new = lambda *a, **k: {L: list(b) for L, b in bases.items()}     # noqa: E731
        new.__defaults__ = self.orig.__defaults__
        C.chan_for = new
        return self

    def __exit__(self, *exc):
        import he_2p_channels as C
        C.chan_for = self.orig
        return False


def tiny_bases(omega=2, ladder="r4", sizes=None):
    pw, dp, C, ea = _pw()
    sizes = TINY if sizes is None else sizes
    full = C.chan_for(omega, pw.SETS, 0, steep=pw.LADDERS[ladder])
    return {L: list(b)[:sizes[L]] for L, b in full.items()}


def check(omega=2, ladder="r4"):
    """The coupled case on tiny bases against he_2p_pwf.rows, field by field; then Phi(3) on the same channels."""
    pw, dp, C, ea = _pw()
    bases = tiny_bases(omega, ladder)
    t = time.time()
    ch = channel(omega, ladder, bases=bases)
    ph = phi(omega)
    mine = rows(ch, ph, KS_CHECK)
    ts = time.time() - t
    t = time.time()
    with Tiny(bases):
        ref = pw.rows(omega, ladder, workers=1, ks=KS_CHECK, check_k="1")
    tr = time.time() - t
    res = [(f, mine[f] == ref[f]) for f in FIELDS]
    lines = [f"he_el1p_pwf.py check (W3c run 117): the split route for omega_Phi = omega_ch = {omega} on tiny bases "
             f"{ {L: len(b) for L, b in bases.items()} } (the first functions of chan_for's at omega {omega}, "
             f"ladder {ladder}; never a basis of the rule) against he_2p_pwf.rows. Estimates; no value of E_L1.",
             f"fields: {res}", f"every field equal: {all(e for _, e in res)}",
             f"(a) at k = 1: {[r.get('(a)') for r in mine['rows'] if '(a)' in r]}",
             f"seconds: split {ts:.0f} (channel {ch['seconds']}, phi {ph['seconds']}), he_2p_pwf.rows {tr:.0f}"]
    r3 = rows(ch, phi(omega + 1), KS_CHECK)
    lines.append(f"Phi({omega + 1}) on the same channels: E2 {r3['E2']}, k0 {r3['k0']} (Phi({omega}): {mine['k0']}); "
                 f"rows differ from Phi({omega})'s at every node: "
                 f"{all(a['B'] != b['B'] and a['Q'] != b['Q'] for a, b in zip(mine['rows'], r3['rows']))}")
    print("\n".join(lines))
    return all(e for _, e in res), lines


GAP_OUT = os.path.join(HERE, "he_el1p_pwf_gaps.json")


def store_gap(key, rec, path=GAP_OUT):
    """Add one record under a lock (two jobs may finish together)."""
    import fcntl
    import json
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_el1p_pwf_gaps.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(path)) if os.path.exists(path) else {}
        allr[key] = rec
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, path)


def gaps(omega_ch, ladder, omegas_phi, extra=0, workers=1, ch=None, path=GAP_OUT):
    """Run 117, after the first push: P_pwf's basis gaps gap_u = lim k T_u - A1 direct_u (u = B, A, Q; section 84's
    gap of the delta psi part) for several Phi on one channel build, no node solve. Records under
    "omega_Phi omega_ch ladder extraN" in he_el1p_pwf_gaps.json."""
    import he_2p_pwf_gap as gap_mod
    gap_mod.install()       # the dense ladders (r2xa and others) of he_2p_pwf_gap.EXTRA
    ch = channel(omega_ch, ladder, extra) if ch is None else ch
    out = {}
    print(f"  channels omega_ch {omega_ch} {ladder} extra{extra}: { {L: d['n'] for L, d in ch['data'].items()} }, "
          f"built in {ch['seconds']} s", flush=True)
    for om in omegas_phi:
        t = time.time()
        ph = phi(om, workers=workers)
        at = attach(ch, ph, workers)
        with mp.workdps(40):
            lim = {k: v.mid().str(20, radius=False) for k, v in at["lim"].items()}
            gap = {k: mp.nstr(mp.mpf(lim[k]) - at["a1"][k], 8) for k in SGN}
            rec = {"omega_phi": om, "omega_ch": omega_ch, "ladder": ladder, "extra": extra,
                   "channels": {L: d["n"] for L, d in ch["data"].items()}, "N_dpsi": len(ph["fb"]),
                   "limit": lim, "A1 direct": {k: mp.nstr(v, 20) for k, v in at["a1"].items()}, "gap": gap,
                   "k0": at["k0"].mid().str(20, radius=False),
                   "seconds": {"channel": ch["seconds"], "phi": ph["seconds"], "attach": at["seconds"],
                               "this Phi": round(time.time() - t)}}
        key = f"{om} {omega_ch} {ladder} extra{extra}"
        store_gap(key, rec, path)
        out[key] = rec
        print(f"  {key}: gap B {gap['B']}, A {gap['A']}, Q {gap['Q']}; delta psi {rec['N_dpsi']} functions; "
              f"{rec['seconds']}", flush=True)
    return out


def gaps_read(path=GAP_OUT, ladder="r2xa", extra=0):
    """The gaps' table: per part, gap(Phi, omega_ch) for every stored pair, and the ratio between channel bases."""
    import json
    allr = json.load(open(path, encoding="utf-8"))
    recs = {(r["omega_phi"], r["omega_ch"]): r for r in allr.values() if r["ladder"] == ladder and r["extra"] == extra}
    oms = sorted({om for om, _ in recs})
    chs = sorted({c for _, c in recs})
    lines = [f"he_el1p_pwf.py gaps (W3c run 117): P_pwf's basis gaps gap_u = lim k T_u - A1 direct_u on chan_for's "
             f"channels at omega_ch {chs} ({ladder}, extra {extra}), Phi(omega_Phi) decoupled; u = B and A (delta psi's "
             "forms), Q (the Q part). Estimates; no value of E_L1.",
             "channels: " + "; ".join(f"omega_ch {c}: {next(r['channels'] for (o, cc), r in recs.items() if cc == c)}"
                                      for c in chs)]
    with mp.workdps(30):
        for u in ("B", "A", "Q"):
            lines.append(f"part {u}: omega_Phi | " + " | ".join(f"gap at omega_ch {c}" for c in chs)
                         + (f" | ratio omega_ch {chs[-1]}/{chs[0]}" if len(chs) > 1 else ""))
            for om in oms:
                g = [recs[(om, c)]["gap"][u] if (om, c) in recs else "-" for c in chs]
                ratio = ""
                if len(chs) > 1 and all(x != "-" for x in g):
                    ratio = " | " + mp.nstr(mp.mpf(g[-1]) / mp.mpf(g[0]), 4)
                lines.append(f"  {om} | " + " | ".join(g) + ratio)
    lines.append("seconds per Phi (phi, attach): " + "; ".join(
        f"({om}, {c}): {recs[(om, c)]['seconds']['phi']}, {recs[(om, c)]['seconds']['attach']}"
        for om, c in sorted(recs)))
    print("\n".join(lines))
    return lines


STORED = ("he_2p_pwf_gap_rows.json", "4 d4", 4, "d4")     # run 81's record (he_2p_pwf_gap.py: ladder d4, 7 nodes)


def stored(case=STORED, workers=2):
    """The split route for omega_Phi = omega_ch on a stored record's channel bases, against that record."""
    import json
    import he_2p_pwf_gap as gap
    gap.install()
    fname, key, omega, ladder = case
    ref = json.load(open(os.path.join(HERE, fname), encoding="utf-8"))[key]
    t = time.time()
    ch = channel(omega, ladder)
    ph = phi(omega, workers=workers)
    mine = rows(ch, ph, [r["k"] for r in ref["rows"]], check_k="1", workers=workers)
    res = [(f, mine[f] == ref[f]) for f in FIELDS]
    lines = [f"he_el1p_pwf.py stored (W3c run 117): the split route for omega_Phi = omega_ch = {omega} on the channel "
             f"bases of the stored record {key!r} ({fname}, run 81; ladder {ladder}, channels {mine['channels']}, "
             f"delta psi {mine['N_dpsi']} functions, {len(ref['rows'])} nodes) against that record. Estimates.",
             f"fields: {res}", f"every field equal: {all(e for _, e in res)}",
             f"seconds: {mine['seconds']}, in all {time.time() - t:.0f} on {workers} workers; the stored record's "
             f"{ref['seconds']}"]
    print("\n".join(lines))
    return all(e for _, e in res), lines


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "gaps_read":
        lines = gaps_read()
        with open(os.path.join(HERE, "he_el1p_pwf_gaps_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        sys.exit(0)
    if a and a[0] == "gaps":        # gaps OMEGA_CH LADDER OMEGAS_PHI [EXTRA [WORKERS]]
        gaps(int(a[1]), a[2], [int(x) for x in a[3].split(",")], int(a[4]) if len(a) > 4 else 0,
             int(a[5]) if len(a) > 5 else 1)
        sys.exit(0)
    if a and a[0] == "stored":
        ok, lines = stored()
        with open(os.path.join(HERE, "he_el1p_pwf_stored_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        sys.exit(0 if ok else 1)
    if a and a[0] == "check":
        ok, lines = check()
        with open(os.path.join(HERE, "he_el1p_pwf_check_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        sys.exit(0 if ok else 1)
    raise SystemExit(__doc__)
