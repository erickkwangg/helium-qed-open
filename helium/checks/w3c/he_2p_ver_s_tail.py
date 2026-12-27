"""W3c (blind checker), run 101: P_ver's ³S part of 2³P through rule HE-E1's tail estimator (NOTES.md section 117).
Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or a published value. No
integral over k for a value, no value of E_L1, no QED number.

Why. Runs 98 to 100 (sections 114 to 116) found that a basis step of P_ver's ³Pᵉ part moves the fitted tail of rule
HE-E1's estimator (hep_el1_tail: y = k^1.5 R fitted on G(12)'s P2 nodes with k >= 300, integrated beyond 1e4) 8 to 50
times more than the part below 1e4, by kind, and proposed that rule HE2P-E1 count each basis term as gap x K x A.
Section 116 left the ³S channel's tail open. Sections 110 to 112 chose P_ver's ³S basis for the rule: the steep pairs
with r12's power c <= 2 and total degree <= omega (he_2p_pwf_cap.chan_for_cap at raise 1, cmax 2), on which the extra
step 0 -> 1 below 1e4 was 0.025 of the plain one at omega 4 "with the rest growing with k". This file puts the ³S steps
through the same table (he_2p_ver_pe_tail.step_table), with Y_S = k [p_S - c_S] (the full row, pole included, each
record's own c_S) and Delta g = the fall of the ³S source gap, c_S(b) - c_S(a).

This file:
  build LADDER OMEGA WORKERS [extraN] [raise=R] [amax=A] [cmax=C]   P_ver's ³S part alone (he_2p_ver_lnk.rows with
        channels ("S",), the 2³S state refined by approximate solves, as he_2p_ver_c2.build) on chan_for_cap at these
        limits (defaults raise 0, amax 1, cmax 1: chan_for itself, function by function), at the 16 stored nodes and
        G(12)'s 36; records in he_2p_ver_s_tail_rows.json under "S OMEGA LADDER[ extraN] cap+R[ amaxA][ cmaxC] G12".
  sizes LADDER OMEGA [words]   the ³S channel's size on chan_for and on chan_for_cap at the limits (no matrices).
  stored           the 16-node proxy table for the stored ³S steps (he_2p_ver_lnk_rows.json, he_2p_ver_c2_rows.json).
  steps [OMEGA]    the full table (G(12) and the proxy) for the steps between this file's records, and their ³S gaps
        c_S(Phi) - c_S (C_S_PHI from he_2p_ver_pe_v.exact_c).
  left             for each omega 4 step of this file, the gap its larger basis leaves x the step's own K_total.
  shape            per node, a stored omega 4 ³S step's Delta Y/Delta g over ³Pᵉ's bottom-kind step's.
  table            one line per step: Delta g, below 1e4, K, above / below, growth, A and its range.
  residual         what section 111's ³S bases at omega 4 leave with the tail: gap x K_total of the extra step between
        them, by its 16-node proxy, corrected by G(12)/proxy of the same step at omega 2, and (once this file's omega 4
        records exist) by that step on G(12) itself.

Nothing imports this file but its test, so it is not in rule HE2P-E3's import closure; no existing file changes.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_s_tail.py build LADDER OMEGA WORKERS [words]
      python helium/checks/w3c/he_2p_ver_s_tail.py sizes LADDER OMEGA [words]
      python helium/checks/w3c/he_2p_ver_s_tail.py stored
      python helium/checks/w3c/he_2p_ver_s_tail.py steps [OMEGA]
      python helium/checks/w3c/he_2p_ver_s_tail.py residual
      python helium/checks/w3c/he_2p_ver_s_tail.py table
      python helium/checks/w3c/he_2p_ver_s_tail.py shape
      python helium/checks/w3c/he_2p_ver_s_tail.py left
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_ver_lnk as vl  # noqa: E402  (imports he_2p_verk, which sets the paths)
import he_2p_ver_pe_tail as pt  # noqa: E402

OUT = os.path.join(HERE, "he_2p_ver_s_tail_rows.json")
C2_OUT = os.path.join(HERE, "he_2p_ver_c2_rows.json")


def words_of(words):
    """extraN, raise=R, amax=A, cmax=C (defaults 0, 0, 1, 1: the plain chan_for)."""
    extra = next((int(w[5:]) for w in words if w.startswith("extra") and w[5:].isdigit()), 0)
    raise_ = next((int(w[6:]) for w in words if w.startswith("raise=")), 0)
    amax = next((int(w[5:]) for w in words if w.startswith("amax=")), 1)
    cmax = next((int(w[5:]) for w in words if w.startswith("cmax=")), 1)
    return extra, raise_, amax, cmax


def key_of(omega, ladder, extra=0, raise_=0, amax=1, cmax=1):
    return (f"S {omega} {ladder}" + (f" extra{extra}" if extra else "") + f" cap+{raise_}"
            + (f" amax{amax}" if amax != 1 else "") + (f" cmax{cmax}" if cmax != 1 else "") + " G12")


def store(key, r):
    """Add one record to OUT under a lock (two builds may finish together)."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_ver_s_tail_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[key] = r
        tmp = f"{OUT}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, OUT)


def sizes(ladder, omega, words=()):
    import he_2p_channels as C
    import he_2p_pwf as pw
    import he_2p_pwf_cap as cap
    import he_2p_ver_pe as vpe
    extra, raise_, amax, cmax = words_of(words)
    vpe.install()
    original = C.chan_for
    steep = pw.LADDERS[ladder]
    old = C.chan_for(omega, vl.vk.ver.SETS, extra, steep=steep)["S"]
    with cap.Swapped(raise_, amax, cmax):
        new = C.chan_for(omega, vl.vk.ver.SETS, extra, steep=steep)["S"]
    assert C.chan_for is original
    return len(old), len(new)


def build(ladder, omega, workers, words=()):
    import he_2p_channels as C
    import he_2p_pwf_cap as cap
    import he_2p_ver_pe as vpe
    extra, raise_, amax, cmax = words_of(words)
    vpe.install()
    ks = pt.nodes_all()
    original = C.chan_for
    print(f"W3c run 101: P_ver's ³S part of 2³P on channel ladder {ladder} at omega {omega}, the steep pairs' total degree "
          f"<= omega - 1 + {raise_}, a <= {amax}, c <= {cmax} (he_2p_pwf_cap.chan_for_cap), {extra} extra powers on Phi's "
          f"own sets, the 2³S state refined by approximate solves, at {len(ks)} nodes (the 16 stored and G(12)'s 36; "
          "NOTES.md section 117). Estimates.", flush=True)
    with cap.Swapped(raise_, amax, cmax):
        r = vl.rows(omega, ladder, workers, channels=("S",), ks=ks, approx_s=True, extra=extra)
    assert C.chan_for is original
    r.update({"raise": raise_, "amax": amax, "cmax": cmax, "S approx": True, "chan": "S", "grid": "KS+G12"})
    store(key_of(omega, ladder, extra, raise_, amax, cmax), r)
    print({k: v for k, v in r.items() if k != "rows"}, flush=True)
    return r


# ---------------------------------------------------------------- readers

# the stored ³S steps (a -> b), 16 nodes only: he_2p_ver_lnk_rows.json keys, or "c2:" + a he_2p_ver_c2_rows.json key
STORED = (("4 r2x", "4 r2xa"), ("4 r2xa", "4 r2xq"), ("4 r2xq", "4 r2xql"),
          ("4 r2xa", "4 r2xa extra1"), ("4 r2xa extra1", "4 r2xa extra2"),
          ("4 r2xa", "c2:4 r2xa cap+0 cmax2"), ("c2:4 r2xa cap+0 cmax2", "c2:4 r2xa cap+1 cmax2"),
          ("c2:4 r2xa cap+0 cmax2", "c2:4 r2xa extra1 cap+0 cmax2"),
          ("c2:4 r2xa cap+1 cmax2", "c2:4 r2xa extra1 cap+1 cmax2"),
          ("2 r2x", "2 r2xa"), ("2 r2xa", "2 r2xq"), ("2 r2x", "2 r2x extra1"), ("2 r2xa", "2 r2xa extra1"))

# the G(12) steps between this file's records, by ladder and words (a -> b)
STEPS = (("r2xa cap+0", "r2xa extra1 cap+0"), ("r2xa cap+0", "r2xa cap+1 cmax2"),
         ("r2xa cap+1 cmax2", "r2xa extra1 cap+1 cmax2"), ("r2xa extra1 cap+0", "r2xa extra1 cap+1 cmax2"))


# c_S(Phi), the ³S channel's exact basis constant on Phi (he_2p_ver_pe_v.exact_c; run 97, he_2p_ver_pe_v_output.txt)
C_S_PHI = {4: "0.2219261764840637670557642", 2: "0.2224478009013074303852936"}

# section 111's ³S bases for rule HE2P-E1 at omega 4 (c <= 2 and the cap, at extra 0 and 1), and the extra step between
# them at omega 2 (this file's records), whose G(12)/proxy ratios correct the omega 4 proxy in `residual`
RULE4 = ("c2:4 r2xa cap+1 cmax2", "c2:4 r2xa extra1 cap+1 cmax2")
RESIDUAL2 = ("r2xa cap+1 cmax2", "r2xa extra1 cap+1 cmax2")
RESIDUAL4 = RULE4    # the extra step 0 -> 1 on that basis at omega 4 (stored, 16 nodes)
STEPS4 = (("r2xa cap+1 cmax2", "r2xa extra1 cap+1 cmax2"),   # this file's omega 4 records (G(12)), run 101; the
          ("r2xa extra1 cap+1 cmax2", "r2xa extra2 cap+1 cmax2"))   # second after the first push


def gap(r):
    """c_S(Phi) - c_S(basis), the ³S source gap (positive on every basis)."""
    return mp.mpf(C_S_PHI[r["omega"]]) - mp.mpf(r["c_L"]["S"])


def _record(name, plain, c2):
    return c2.get(name[3:]) if name.startswith("c2:") else plain.get(name)


def gaps(omega=2):
    """{key: (functions, gap)} of this file's records at omega."""
    mp.mp.dps = 40
    allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
    return {k: (r["sizes"]["S"], gap(r)) for k, r in allr.items() if r["omega"] == omega}


def residual():
    """What RULE4's bases leave with the tail: gap x K_total per Delta g of the extra step between them (the bottom
    kind; RESIDUAL4 of `stored`, 16-node proxy), K_total = (below + tail)/Delta g, by the proxy alone and by the proxy
    times the G(12)/proxy ratio of the same step at omega 2 (RESIDUAL2), per window and form."""
    mp.mp.dps = 40
    plain = json.load(open(vl.OUT))
    c2 = json.load(open(C2_OUT))
    s4 = stored((RESIDUAL4,))[RESIDUAL4]
    s2 = steps(2, (RESIDUAL2,)).get(RESIDUAL2)
    s4all = {ab: d for ab, d in stored().items() if ab[0].split(":")[-1].startswith("4 ")}
    s4g = steps(4, STEPS4).get(STEPS4[0])   # the same step at omega 4 on G(12), once both records exist (run 101)
    out = {"K below": s4["trap16"] / s4["dg"], "bound steps": len(s4all)}
    for name in RULE4:
        out[(name, "gap")] = gap(_record(name, plain, c2))
    for win in pt.WINDOWS:
        for form in pt.FORMS:
            kp = (s4["trap16"] + s4[("proxy", win, form)]) / s4["dg"]
            ratio = s2[("g12", win, form)] / s2[("proxy", win, form)] if s2 else None
            kc = None if ratio is None else (s4["trap16"] + ratio * s4[("proxy", win, form)]) / s4["dg"]
            out[(win, form)] = (kp, ratio, kc)
            if s4g is not None:
                out[("g12 4", win, form)] = (s4g["g12"] + s4g[("g12", win, form)]) / s4g["dg"]
            # the bound: the largest K_total (proxy) of the stored omega 4 steps, the residual step's ratio applied
            kb = max((d["trap16"] + d[("proxy", win, form)]) / d["dg"] for d in s4all.values())
            out[("bound", win, form)] = kb if ratio is None else kb * max(ratio, 1)
    return out


def left(wanted=STEPS4):
    """For each omega 4 step a -> b of this file's records (G(12)): the gap that b leaves times the step's own K_total
    = (below + tail)/Delta g, per window and form (what b leaves if the rest is of that step's kind)."""
    mp.mp.dps = 40
    allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
    out = {}
    for (a, b), t in steps(4, wanted).items():
        g = gap(allr[f"S 4 {b} G12"])
        out[(a, b)] = {"gap": g, **{(w, f): g * (t["g12"] + t[("g12", w, f)]) / t["dg"]
                                    for w in pt.WINDOWS for f in pt.FORMS}}
    return out


def print_left():
    print("W3c run 101 (after the first push): what each omega 4 basis of this file leaves if the rest is of its last "
          "step's kind: gap x K_total of that step (G(12)), per window and form (NOTES.md section 117). Estimates.",
          flush=True)
    for (a, b), d in left().items():
        print(f"  {b} (after {a}): gap {pt._nstr(d['gap'])}; " + "; ".join(
            f"{w} " + ", ".join(f"{f} {pt._nstr(d[(w, f)], 3)}" for f in pt.FORMS) for w in pt.WINDOWS), flush=True)


def print_residual():
    r = residual()
    print("W3c run 101: what section 111's ³S bases at omega 4 on r2xa leave with the tail (NOTES.md section 117): gap x "
          "K_total, K_total of the extra step between them (bottom kind; 16-node proxy, and the proxy times G(12)/proxy "
          "of the same step at omega 2). Estimates.", flush=True)
    print(f"  K below 1e4 {pt._nstr(r['K below'])}; gaps: " + ", ".join(f"{n} {pt._nstr(r[(n, 'gap')])}" for n in RULE4),
          flush=True)
    for win in pt.WINDOWS:
        for form in pt.FORMS:
            kp, ratio, kc = r[(win, form)]
            terms = ", ".join(f"{n.split(' ', 1)[1]}: {pt._nstr(r[(n, 'gap')] * kp, 3)}"
                              + ("" if kc is None else f" (corrected {pt._nstr(r[(n, 'gap')] * kc, 3)})") for n in RULE4)
            if ("g12 4", win, form) in r:
                kg = r[("g12 4", win, form)]
                terms += (f"; by the omega 4 step on G(12) K_total {pt._nstr(kg)}: "
                          + ", ".join(pt._nstr(r[(n, 'gap')] * kg, 3) for n in RULE4))
            kb = r[("bound", win, form)]
            bound = ", ".join(f"{pt._nstr(r[(n, 'gap')] * kb, 3)}" for n in RULE4)
            print(f"    {win} {form}: K_total proxy {pt._nstr(kp)}, G(12)/proxy at omega 2 {pt._nstr(ratio, 3)}"
                  f"{'' if kc is None else ', corrected ' + pt._nstr(kc)}; term {terms}; bound (largest K_total of the "
                  f"{r['bound steps']} stored omega 4 steps, {pt._nstr(kb)}) {bound}", flush=True)


def stored(wanted=STORED):
    mp.mp.dps = 40
    plain = json.load(open(vl.OUT))
    c2 = json.load(open(C2_OUT)) if os.path.exists(C2_OUT) else {}
    out = {}
    for a, b in wanted:
        ra, rb = _record(a, plain, c2), _record(b, plain, c2)
        if ra is None or rb is None or "S" not in ra["c_L"] or "S" not in rb["c_L"]:
            continue
        dy, dg = pt._dy(ra, rb, "S")
        out[(a, b)] = pt.step_table(dy, dg, have_g12=False)
    return out


def steps(omega=2, wanted=STEPS):
    mp.mp.dps = 40
    allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
    out = {}
    for a, b in wanted:
        ka, kb = f"S {omega} {a} G12", f"S {omega} {b} G12"
        if ka in allr and kb in allr:
            dy, dg = pt._dy(allr[ka], allr[kb], "S")
            out[(a, b)] = pt.step_table(dy, dg, True)
    return out


def print_stored():
    print("W3c run 101: P_ver's ³S part of 2³P, stored basis steps on the 16 nodes (NOTES.md section 117); Y_S = k [p_S "
          "- c_S] (full row, pole included) with each record's own c_S; per Delta g (the ³S gap's fall): K below 1e4 by "
          "the trapezoid, K on [1e4, 1e5], and the 16-node proxy of W3c's tail estimator. Estimates on finite bases.",
          flush=True)
    for (a, b), t in stored().items():
        pt.print_step(f"{a} -> {b}", t, have_g12=False)


def print_steps(omega=2, wanted=STEPS):
    print(f"W3c run 101: P_ver's ³S part of 2³P at omega {omega}, basis steps on the 16 stored nodes and G(12)'s 36 "
          "(NOTES.md section 117); as `stored`, with K below 1e4 by G(12) and W3c's tail estimator on G(12)'s P2 "
          "nodes. Estimates on finite bases.", flush=True)
    for k, (n, g) in gaps(omega).items():
        print(f"  {k}: {n} functions, ³S gap {pt._nstr(g, 5)}", flush=True)
    for (a, b), t in steps(omega, wanted).items():
        pt.print_step(f"{a} -> {b}", t)


PE_BOTTOM4 = ("4 r2xa", "Pe 4 r2xa set:5,3/5@4")   # ³Pᵉ's bottom-kind step at omega 4 (he_2p_ver_pe_v; section 113)
SHAPES = (RESIDUAL4, ("4 r2x", "4 r2xa"), ("4 r2xa", "c2:4 r2xa cap+0 cmax2"),
          ("c2:4 r2xa cap+0 cmax2", "c2:4 r2xa cap+1 cmax2"))


def shape(wanted=SHAPES):
    """Per node k >= 1 of the 16: a stored omega 4 ³S step's Delta Y/Delta g over that of ³Pᵉ's bottom-kind step
    PE_BOTTOM4 (Y_Pe, its own Delta g): a flat ratio means the same shape in k."""
    import he_2p_ver_pe_v as vpv
    mp.mp.dps = 40
    plain = json.load(open(vl.OUT))
    c2 = json.load(open(C2_OUT))
    pe = json.load(open(vpv.OUT))
    dyp, dgp = pt._dy(plain[PE_BOTTOM4[0]], pe[PE_BOTTOM4[1]], "Pe")
    out = {}
    for a, b in wanted:
        dy, dg = pt._dy(_record(a, plain, c2), _record(b, plain, c2), "S")
        out[(a, b)] = [(k, (dy[k] / dg) / (dyp[k] / dgp)) for k in vl.KS[1:]]
    return out


def print_shape():
    print("W3c run 101: shape of the stored omega 4 ³S steps against ³Pᵉ's bottom-kind step (4 r2xa -> Pe 4 r2xa "
          "set:5,3/5@4): per node, (Delta Y/Delta g of the ³S step) / (Delta Y/Delta g of the ³Pᵉ step) (NOTES.md "
          "section 117). Estimates on finite bases.", flush=True)
    for (a, b), pts in shape().items():
        hi = [v for k, v in pts if mp.mpf(k) >= 100]
        print(f"  {a} -> {b}: " + ", ".join(f"{k} {pt._nstr(v, 3)}" for k, v in pts)
              + f"; from k = 100 on {pt._nstr(min(hi), 3)} to {pt._nstr(max(hi), 3)}", flush=True)


def table():
    """One line per step (stored omega 4 and 2 steps by the 16-node proxy; this file's steps by G(12)): Delta g, Delta I1
    below 1e4, K below, [1e4, 1e5] over below, Delta Y's growth, and the total over below (A) with EFGHI on (300, 1e4)
    and its range over the three forms and windows."""
    rows = []
    g12 = {(f"S 2 {a}", f"S 2 {b}"): t for (a, b), t in steps(2).items()}
    g12.update({(f"S 4 {a}", f"S 4 {b}"): t for (a, b), t in steps(4, STEPS4).items()})
    for kind, tabs in (("proxy", stored()), ("g12", g12)):
        for (a, b), t in tabs.items():
            below = t["g12"] if kind == "g12" else t["trap16"]
            tot = {(w, f): (below + t[(kind, w, f)]) / below for w in pt.WINDOWS for f in pt.FORMS if (kind, w, f) in t}
            rows.append({"step": f"{a} -> {b}", "kind": kind, "dg": t["dg"], "below": below, "K": below / t["dg"],
                         "above/below": t["above"] / below, "growth": t["growth"],
                         "A": tot[((300, 10000), "EFGHI")], "A range": (min(tot.values()), max(tot.values()))})
    return rows


def print_table():
    print("W3c run 101: P_ver's ³S steps of 2³P in one table (NOTES.md section 117): Delta g, Delta I1 below 1e4, K below "
          "1e4 per Delta g, [1e4, 1e5] / below, growth of Delta Y from 1e4 to 1e5, A = (below + tail) / below with EFGHI "
          "on (300, 1e4) and its range over EFGHI, EGHI, EFGH and the three windows; 'proxy' rows fit the 16 nodes, "
          "'g12' rows G(12)'s P2 nodes. Estimates.", flush=True)
    for r in table():
        lo, hi = r["A range"]
        print(f"  [{r['kind']}] {r['step']}: dg {pt._nstr(r['dg'], 4)}, below {pt._nstr(r['below'], 4)}, K "
              f"{pt._nstr(r['K'], 3)}, above/below {pt._nstr(r['above/below'], 3)}, growth k^{pt._nstr(r['growth'], 3)}, "
              f"A {pt._nstr(r['A'], 3)} ({pt._nstr(lo, 3)} to {pt._nstr(hi, 3)}); with the tail "
              f"{pt._nstr(r['below'] * r['A'], 3)} ({pt._nstr(min(r['below'] * lo, r['below'] * hi), 3)} to "
              f"{pt._nstr(max(r['below'] * lo, r['below'] * hi), 3)})", flush=True)


def main(argv):
    if argv and argv[0] == "shape":
        print_shape()
        return
    if argv and argv[0] == "table":
        print_table()
        return
    if argv and argv[0] == "left":
        print_left()
        return
    if argv and argv[0] == "residual":
        print_residual()
        return
    if argv and argv[0] == "build":
        build(argv[1], int(argv[2]), int(argv[3]), argv[4:])
        return
    if argv and argv[0] == "sizes":
        print(sizes(argv[1], int(argv[2]), argv[3:]))
        return
    if argv and argv[0] == "stored":
        print_stored()
        return
    if argv and argv[0] == "steps":
        omega = int(argv[1]) if len(argv) > 1 else 2
        print_steps(omega, STEPS4 if omega == 4 else STEPS)
        return
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
