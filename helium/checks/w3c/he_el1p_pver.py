"""W3c run 114: P_ver's pole-free channels (³Pᵉ, ³Dᵉ) of 2³P with Phi's omega decoupled from the channel basis's, one
H_B build serving several Phi (rule HE2P-E1's draft, NOTES.md section 128's open item 1; section 130). Blind to the lead
(section 0). Estimates on finite bases; nothing is compared with the lead's or a published value. No value of E_L1, no
QED number.

Why. P_ver's code builds Phi and the channels at one omega (he_2p_verk.channel_data: dp.State(omega) and
chan_for(omega, ...)). Section 129 proposed Phi at omega 7 with P_ver's channels at omega 5, from source gaps only, and
left the rows untested. In he_2p_verk's matrix route the costly part, H_B's matrix elements between channel functions
(he_2p_ver.build), does not depend on Phi; Phi enters only through E, N, <P^2>, <H_B>, the sources b = <chi|P|Phi> and
q = <chi|Q|v> and the E-dependent combinations HB(E) = HB0 - (E^2/2) S + 2 E Qm and QB(E) = Qm - (E/2) S. So this file
splits he_2p_verk.channel_data into

  channel(L, omega_ch, ladder, variant, workers)   the basis (he_2p_ver_pe_v.pe_basis or he_2p_ver_pe_tail.de_basis of
        the variant), H and S exact, and H_B's parts HB0, Qm, Sm: built once;
  phi(omega_Phi)                                   Phi's state, E, N, <P^2> (he_2p_pwf.a1_direct), <H_B> (dp.first);
  attach(ch, ph)                                   Phi's sources on the basis and HB(E), QB(E): seconds;
  rows(ch, ph, ks)                                 he_2p_ver_pe.rows_one's rows p_L(k) = W_L F_L(k)/N, c_L and a_L,
                                                   in the same record format,

with every operation in the order channel_data and rows_one use, so that for omega_Phi = omega_ch the record equals
rows_one's to every stored digit (checked here against the stored records "Pe 2 r2xa base G12" and
"Pe 4 r2xa set:5,3/5@4+set:5,2@4+set:5/4,2@4 G12" of he_2p_ver_pe_tail_rows.json). Records go to he_el1p_pver_rows.json under "L omega_Phi omega_ch LADDER VARIANT".

`steps` reads the records: per channel basis, the Phi steps Phi(a) -> Phi(b) at fixed omega_ch, and per Phi the channel
steps omega_ch a -> b, each as Delta Y = Delta (k [p_L - c_L]) with each record's own c_L, through run 99's step table
(he_2p_ver_pe_tail.step_table: G(12)'s sum below 1e4 and the fitted tail beyond it, EFGHI on (300, 1e4)), with Delta c_L,
and the source gap c_L(Phi) - c_L(basis) (he_2p_ver_pe_v.exact_c). It tests whether a Phi step measured on a small
channel basis equals the one measured on a larger basis (section 129's proposal assumes the omega errors separate).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_pver.py build L OMEGA_CH LADDER VARIANT WORKERS OMEGA_PHI [...]
      python helium/checks/w3c/he_el1p_pver.py check     (the coupled omega 2 and 4 cases against stored records)
      python helium/checks/w3c/he_el1p_pver.py steps     (output he_el1p_pver_steps_output.txt)
      python helium/checks/w3c/he_el1p_pver.py costs     (the node solves' cost per node; output he_el1p_pver_costs_output.txt)
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

OUT = os.path.join(HERE, "he_el1p_pver_rows.json")
STORED = os.path.join(HERE, "he_2p_ver_pe_tail_rows.json")


def _mods():
    import he_2p_verk as vk
    return vk, vk.vd, vk.ver, vk.C, vk.dp, vk.hv, vk.hp, vk.ea


def basis_of(L, omega_ch, ladder, variant):
    """The variant's basis of channel L at omega_ch on the ladder (the functions and order rows_one would use)."""
    import he_2p_pwf as pw
    import he_2p_ver_pe as vpe
    import he_2p_ver_pe_tail as vpt
    import he_2p_ver_pe_v as vpv
    vk, vd, ver, C, dp, hv, hp, ea = _mods()
    vpe.install()
    steep = pw.LADDERS[ladder] if ladder and ladder != "none" else ()
    extra, adds = vpv.parse(variant)
    if L == "Pe":
        return vpv.pe_basis(omega_ch, ver.SETS, extra, steep, adds)
    if L == "De":
        return vpt.de_basis(omega_ch, ver.SETS, extra, steep, adds)
    raise ValueError("the pole-free channels only (Pe, De)")


def channel(L, omega_ch, ladder="r2xa", variant="base", workers=1, prec=None, basis=None):
    """Channel L's Phi-independent matrices: H, S exact and in arb, HB0, Qm, Sm (he_2p_verk.channel_data's steps)."""
    vk, vd, ver, C, dp, hv, hp, ea = _mods()
    prec = vk.PREC if prec is None else prec
    mp.mp.dps = ea.DPS
    t0 = time.time()
    dp.hb.install()
    vd.all_terms((1, 2, 3))
    if basis is None:
        basis = basis_of(L, omega_ch, ladder, variant)
    n = len(basis)
    old = flint.ctx.prec
    flint.ctx.prec = dp.PREC        # channel_data builds after dp.first, which leaves flint at dp.PREC (640 bits)
    try:
        mats = ver.build(basis, workers, L=L)
        H, S = C.channel_matrices(L, basis)
    finally:
        flint.ctx.prec = old
    flint.ctx.prec = prec
    try:
        HB0 = ver._arbm({i: {j: mp.fsum(ver.hb_parts({k: mats[k][i][j] for k in ver.NAMES}).values())
                             for j in range(n)} for i in range(n)}, n)
        Qm, Sm = ver._arbm(mats["Qm"], n), ver._arbm(mats["S"], n)
        out = {"L": L, "omega_ch": omega_ch, "ladder": ladder, "variant": variant, "basis": basis, "n": n, "prec": prec,
               "Hx": H, "Sx": S, "H": flint.arb_mat(H), "S": flint.arb_mat(S), "HB0": HB0, "Qm": Qm, "Sm": Sm}
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    return out


def phi(omega_phi):
    """Phi(omega_Phi)'s data as he_2p_verk.channel_data takes them: state, E, N, <P^2>, <H_B> (45 digits)."""
    import he_2p_pwf as pw
    vk, vd, ver, C, dp, hv, hp, ea = _mods()
    mp.mp.dps = ea.DPS
    t0 = time.time()
    hb_av = mp.mpf(dp.fmt(dp.first(omega_phi)["HB"], 45))
    dp.hb.install()
    vd.all_terms((1, 2, 3))
    st = dp.State(omega_phi)
    vec = st.vec
    E = mp.mpf(dp.fmt(st.E, 45))
    X = (vec.V[1], vec.V[2])
    N = hv.vec_dot(X, X)
    p2 = pw.a1_direct(st)["P2"]
    xq = flint.fmpq_mat([[x] for x in st.xq])
    flint.ctx.prec = dp.PREC        # dp.first leaves flint at dp.PREC; set it back to that explicitly
    return {"omega_phi": omega_phi, "st": st, "vec": vec, "E": E, "N": N, "<P^2>": p2, "<H_B>": hb_av, "xq": xq,
            "seconds": round(time.time() - t0)}


def attach(ch, ph):
    """Phi's sources on the channel basis and the E-dependent matrices: he_2p_verk.channel_data's per-channel dict."""
    vk, vd, ver, C, dp, hv, hp, ea = _mods()
    L, basis, n = ch["L"], ch["basis"], ch["n"]
    t0 = time.time()
    old = flint.ctx.prec
    flint.ctx.prec = dp.PREC        # as in channel_data (after dp.first)
    try:
        b = C.source_matrix(L, basis, ph["st"].basis, "vel") * ph["xq"]
        if L == "Pe":
            D = ver.curl_phi(ph["vec"])
            qr = [2 * vd.integ(hp.prim_fn(p), D, vd.mul(ver.QMON, ver.C2)) for p in basis]
        else:
            _, qr = vd.de_sources(basis, vd.de_source_fns(ph["vec"], "vel"))
    finally:
        flint.ctx.prec = old
    flint.ctx.prec = ch["prec"]
    try:
        Ea = vk._a(ph["E"])
        ba = flint.arb_mat(b)
        d = {"n": n, "H": ch["H"], "S": ch["S"], "b": ba, "Sm": ch["Sm"], "Qm": ch["Qm"],
             "HBE": ch["HB0"] - (Ea * Ea / 2) * ch["Sm"] + 2 * Ea * ch["Qm"], "QBE": ch["Qm"] - (Ea / 2) * ch["Sm"],
             "q": flint.arb_mat([[vk._a(qr[i]) - Ea / 2 * ba[i, 0]] for i in range(n)])}
    finally:
        flint.ctx.prec = old
    d["seconds"] = round(time.time() - t0)
    return d


def rows(ch, ph, ks, d=None):
    """he_2p_ver_pe.rows_one's record for Phi(omega_Phi) on this channel basis."""
    vk = _mods()[0]
    L = ch["L"]
    t0 = time.time()
    if d is None:
        d = attach(ch, ph)
    E, N, p2, hb_av = ph["E"], ph["N"], ph["<P^2>"], ph["<H_B>"]
    out = {"omega_phi": ph["omega_phi"], "omega_ch": ch["omega_ch"], "ladder": ch["ladder"], "variant": ch["variant"],
           "chan": L, "sizes": {L: ch["n"]}, "E": mp.nstr(E, 20), "<H_B>": mp.nstr(hb_av, 16), "<P^2>": mp.nstr(p2, 16),
           "seconds channel": ch["seconds"], "seconds phi": ph["seconds"], "seconds attach": d["seconds"]}
    old = flint.ctx.prec
    flint.ctx.prec = ch["prec"]
    try:
        Ea, hb, Na = vk._a(E), vk._a(hb_av), vk._a(N)
        W = flint.arb(vk.C.WEIGHTS[L])
        z = d["S"].solve(d["b"], algorithm="approx")
        cl = W * (d["b"].transpose() * z)[0, 0] / (2 * Na)
        al = 2 * W * ((d["q"].transpose() * z)[0, 0] - (z.transpose() * d["QBE"] * z)[0, 0]) / Na
        out["c_L"] = {L: cl.mid().str(20, radius=False)}
        out["a_L"] = {L: al.mid().str(20, radius=False)}
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            v = W * vk.plain_F(d, Ea, k, hb) / Na
            table.append({"k": kstr, L: v.mid().str(25, radius=False)})
        out["rows"] = table
    finally:
        flint.ctx.prec = old
    out["seconds rows"] = round(time.time() - t0)
    return out


def key_of(L, omega_phi, omega_ch, ladder, variant):
    return f"{L} {omega_phi} {omega_ch} {ladder} {variant}"


def store(key, r, path=OUT):
    """Add one record under a lock (jobs may finish together)."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_el1p_pver_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(path)) if os.path.exists(path) else {}
        allr[key] = r
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, path)


def build(L, omega_ch, ladder, variant, workers, omegas_phi, ks=None, path=OUT):
    """One channel build, then the rows of every Phi(omega_Phi) on it, each stored as it is made."""
    import he_2p_ver_pe_tail as vpt
    ks = vpt.nodes_all() if ks is None else ks
    ch = channel(L, omega_ch, ladder, variant, workers)
    print(f"  channel {L} omega_ch {omega_ch} {ladder} {variant}: {ch['n']} functions, built in {ch['seconds']} s",
          flush=True)
    out = {}
    for om in omegas_phi:
        ph = phi(om)
        r = rows(ch, ph, ks)
        key = key_of(L, om, omega_ch, ladder, variant)
        store(key, r, path)
        out[key] = r
        print(f"  {key}: c_{L} {r['c_L'][L]}, a_{L} {r['a_L'][L]}; Phi {ph['seconds']} s, sources "
              f"{r['seconds attach']} s, rows {r['seconds rows']} s", flush=True)
    return out


# the coupled cases (omega_Phi = omega_ch) of this file's records against run 99's stored records (rows_one's)
CHECKS = ((("Pe", 2, 2, "r2xa", "base"), "Pe 2 r2xa base G12"),
          (("Pe", 4, 4, "r2xa", "set:5,3/5@4+set:5,2@4+set:5/4,2@4"), "Pe 4 r2xa set:5,3/5@4+set:5,2@4+set:5/4,2@4 G12"))


def check(path=OUT, stored=STORED, which=CHECKS[0]):
    """One coupled case against he_2p_ver_pe_tail's stored record: (number of rows, rows differing, fields
    differing)."""
    mine = json.load(open(path))[key_of(*which[0])]
    ref = json.load(open(stored))[which[1]]
    fields = [f for f in ("E", "<H_B>", "<P^2>", "c_L", "a_L", "sizes") if mine[f] != ref[f]]
    bad = [a["k"] for a, b in zip(mine["rows"], ref["rows"]) if a != b]
    assert len(mine["rows"]) == len(ref["rows"])
    return len(ref["rows"]), bad, fields


# ---------------------------------------------------------------- reading the records

def _Y(r):
    L = r["chan"]
    c = mp.mpf(r["c_L"][L])
    return {e["k"]: mp.mpf(e["k"]) * (mp.mpf(e[L]) - c) for e in r["rows"]}


def step(ra, rb):
    """Run 99's step table for ra -> rb (any two records on the same nodes; Phi may differ): Delta Y with each record's
    own c_L, its G(12) sum below 1e4 and the EFGHI tail on (300, 1e4) beyond it, and Delta c_L."""
    import he_2p_ver_pe_tail as vpt
    mp.mp.dps = 40
    L = ra["chan"]
    ya, yb = _Y(ra), _Y(rb)
    dy = {k: yb[k] - ya[k] for k in ya}
    dc = mp.mpf(rb["c_L"][L]) - mp.mpf(ra["c_L"][L])
    t = vpt.step_table(dy, dc if dc != 0 else mp.mpf(1), True, forms=("EFGHI",), windows=((300, 10000),))
    below, tail = t["g12"], t[("g12", (300, 10000), "EFGHI")]
    return {"below": below, "tail": tail, "total": below + tail, "dc": dc,
            "dY 1e4": dy["10000"], "dY 1e5": dy["100000"]}


def kind(variant):
    """The variant with its degrees written @w, so that one kind of basis can be followed across omega_ch."""
    import re
    return re.sub(r"@\d+", "@w", variant)


def lin(dy):
    """The draft rule estimator (he_el1p.estimate: G(12), EFGHI+d on (300, 1e4), K = 1e4) on rows dy {k: value} with
    every constant 0 and no pole: a linear functional of the rows. Alone it is not an I1 value when dy is a Phi step
    (the constants' change is not subtracted); between two channel bases at the same Phi's it is, since the constants
    are Phi's own and cancel."""
    import he_el1p as e1
    W = e1.grid()
    zero = {n: mp.mpf(0) for n in ("A1", "B1", "C1", "D1")}
    return e1.estimate({k: (dy[k], dy[k]) for k in W}, zero)["I1"]


def separability(recs_a, recs_b):
    """recs_x: {omega_Phi: record} on channel bases a and b (the same kind). Per Phi step p -> q common to both:
    Lin(Delta Y) on each, their difference (the channel bases' disagreement on the Phi step, an I1 value) and the
    Delta c_L on each."""
    mp.mp.dps = 40
    out = []
    oms = sorted(set(recs_a) & set(recs_b))
    for p, q in zip(oms[:-1], oms[1:]):
        row = {"step": (p, q)}
        for name, recs in (("a", recs_a), ("b", recs_b)):
            ya, yb = _Y(recs[p]), _Y(recs[q])
            L = recs[p]["chan"]
            row["lin " + name] = lin({k: yb[k] - ya[k] for k in ya})
            row["dc " + name] = mp.mpf(recs[q]["c_L"][L]) - mp.mpf(recs[p]["c_L"][L])
        row["lin b - a"] = row["lin b"] - row["lin a"]
        out.append(row)
    return out


def records(path=OUT, stored=STORED):
    """This file's records, plus the stored coupled records of he_2p_ver_pe_tail_rows.json (Phi and the channel at one
    omega, made by he_2p_ver_pe.rows_one) that it does not hold, in this file's format with "stored" set."""
    allr = json.load(open(path)) if os.path.exists(path) else {}
    out = dict(allr)
    if stored and os.path.exists(stored):
        for key, r in json.load(open(stored)).items():
            if r.get("grid") != "KS+G12" or r.get("chan") not in ("Pe", "De") or r.get("extra"):
                continue
            mine = key_of(r["chan"], r["omega"], r["omega"], r["ladder"], r["variant"])
            if mine not in allr:
                out[mine] = dict(r, omega_phi=r["omega"], omega_ch=r["omega"], stored=key)
    return out


def exact_c(omegas, L):
    """c_L(Phi) on Phi directly (he_2p_ver_pe_v.exact_c), per omega_Phi."""
    import he_2p_ver_pe_v as vpv
    return {om: vpv.exact_c(om)["c"][L] for om in omegas}


WANTED_KINDS = ("base", "set:5,3/5@w+set:5,2@w+set:5/4,2@w")


def print_steps(path=OUT, stored=STORED, kinds=WANTED_KINDS):
    mp.mp.dps = 40
    allr = {k: r for k, r in records(path, stored).items() if kind(r["variant"]) in kinds}
    print("W3c run 114: P_ver's pole-free channels with Phi's omega decoupled from the channel basis's "
          "(he_el1p_pver_rows.json, and stored coupled records of he_2p_ver_pe_tail_rows.json marked 'stored'; NOTES.md "
          "section 130). Steps of the rows Y = k [p_L - c_L], each record's own c_L: G(12) below 1e4, EFGHI tail on "
          "(300, 1e4) beyond it, in I1's units. Estimates.")
    by = {}
    for key, r in allr.items():
        by.setdefault((r["chan"], r["omega_ch"], r["ladder"], r["variant"]), {})[r["omega_phi"]] = r
    oms = sorted({r["omega_phi"] for r in allr.values()})
    ex = {L: exact_c(oms, L) for L in sorted({r["chan"] for r in allr.values()})}
    for (L, och, lad, var), recs in sorted(by.items()):
        print(f" {L} channel at omega_ch {och} on {lad} {var} ({recs[min(recs)]['sizes'][L]} functions):")
        for om in sorted(recs):
            r = recs[om]
            gap = ex[L][om] - mp.mpf(r["c_L"][L])
            print(f"   Phi({om}){' (stored, ' + r['stored'] + ')' if 'stored' in r else ''}: c_{L} {r['c_L'][L]}, gap "
                  f"c_{L}(Phi) - c_{L} {mp.nstr(gap, 5)}, a_{L} {mp.nstr(mp.mpf(r['a_L'][L]), 6)}")
        ks = sorted(recs)
        for a, b in zip(ks[:-1], ks[1:]):
            s = step(recs[a], recs[b])
            ya, yb = _Y(recs[a]), _Y(recs[b])
            print(f"   Phi step {a} -> {b}: below {mp.nstr(s['below'], 6)}, tail {mp.nstr(s['tail'], 6)}, total "
                  f"{mp.nstr(s['total'], 6)}; Lin {mp.nstr(lin({k: yb[k] - ya[k] for k in ya}), 6)} (not an I1 value "
                  f"alone); Delta c_{L} {mp.nstr(s['dc'], 6)}")
    groups = {}
    for (L, och, lad, var), recs in by.items():
        for om, r in recs.items():
            groups.setdefault((L, lad, kind(var), om), {})[och] = r
    for (L, lad, kd, om), recs in sorted(groups.items()):
        ks = sorted(recs)
        for a, b in zip(ks[:-1], ks[1:]):
            s = step(recs[a], recs[b])
            ya, yb = _Y(recs[a]), _Y(recs[b])
            print(f" {L} {lad} {kd}, Phi({om}): channel step omega_ch {a} -> {b}: below {mp.nstr(s['below'], 6)}, "
                  f"tail {mp.nstr(s['tail'], 6)}, total {mp.nstr(s['total'], 6)}; Lin (an I1 value at fixed Phi) "
                  f"{mp.nstr(lin({k: yb[k] - ya[k] for k in ya}), 6)}; Delta c_{L} {mp.nstr(s['dc'], 6)}")
    print(" Separability: each Phi step through the draft estimator (Lin, constants 0) on two channel bases of one kind; "
          "Lin b - Lin a is an I1 value (the channel bases' disagreement on that Phi step):")
    kinds_ = {}
    for (L, och, lad, var), recs in by.items():
        kinds_.setdefault((L, lad, kind(var)), {})[och] = recs
    for (L, lad, kd), per in sorted(kinds_.items()):
        ochs = sorted(per)
        for a, b in zip(ochs[:-1], ochs[1:]):
            for r in separability(per[a], per[b]):
                p, q = r["step"]
                print(f"  {L} {lad} {kd}, omega_ch {a} vs {b}, Phi {p} -> {q}: Lin {mp.nstr(r['lin a'], 6)} vs "
                      f"{mp.nstr(r['lin b'], 6)}, b - a {mp.nstr(r['lin b - a'], 6)}; Delta c_{L} "
                      f"{mp.nstr(r['dc a'], 5)} vs {mp.nstr(r['dc b'], 5)}")
    return by


# The draft's P_ver channel sizes on r2xa (he_el1p_design, NOTES.md section 128's table): omega 4 and 5
DRAFT_SIZES = {"S": (842, 1099), "Pe": (546, 770), "De": (1550, 2174)}


def costs(path=OUT):
    """Per record of this file: functions n, the 52 nodes' solves (seconds rows - seconds attach) per node, with the
    least-squares exponent of time per node against n, and that law's time for the draft's P_ver sizes (estimates; one
    process, the solves in sequence as he_2p_ver_pe.rows_one does them)."""
    mp.mp.dps = 30
    pts = []
    for key, r in sorted(records(path, stored=None).items()):
        n = r["sizes"][r["chan"]]
        per = (r["seconds rows"] - r["seconds attach"]) / len(r["rows"])
        pts.append((n, per, key))
    pts = [p for p in pts if p[1] > 0]
    xs = [mp.log(n) for n, _, _ in pts]
    ys = [mp.log(t) for _, t, _ in pts]
    xm, ym = sum(xs) / len(xs), sum(ys) / len(ys)
    slope = sum((x - xm) * (y - ym) for x, y in zip(xs, ys)) / sum((x - xm) ** 2 for x in xs)
    pre = mp.e ** (ym - slope * xm)
    law = {L: {n: pre * mp.mpf(n) ** slope for n in ns} for L, ns in DRAFT_SIZES.items()}
    return pts, slope, pre, law


def print_costs(path=OUT):
    pts, slope, pre, law = costs(path)
    print("W3c run 114: the node solves' cost per node by basis size (he_el1p_pver_rows.json; estimates)")
    for n, per, key in pts:
        print(f"  {key}: n {n}, {per:.3f} s per node")
    print(f"  least squares: t = {mp.nstr(pre, 4)} n^{mp.nstr(slope, 4)} s per node")
    for L, d in law.items():
        print("  " + L + ": " + ", ".join(f"n {n}: {mp.nstr(t, 3)} s per node, {mp.nstr(52 * t / 3600, 3)} h for 52 nodes"
                                          for n, t in d.items()))
    nmax = max(n for n, _, _ in pts)
    tmax = sum(t for n, t, _ in pts if n == nmax) / len([1 for n, _, _ in pts if n == nmax])
    print(f"  LU's n^3 law from the largest basis here (n {nmax}, mean {tmax:.3f} s per node):")
    for L, ns in DRAFT_SIZES.items():
        print("  " + L + ": " + ", ".join(f"n {n}: {tmax * (n / nmax) ** 3:.3g} s per node, "
                                          f"{52 * tmax * (n / nmax) ** 3 / 3600:.3g} h for 52 nodes" for n in ns))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "build" and len(a) >= 7:
        print(f"W3c run 114, he_el1p_pver.py {' '.join(a)}: P_ver's {a[1]} channel with Phi's omega decoupled "
              "(NOTES.md section 130; estimates)", flush=True)
        build(a[1], int(a[2]), a[3], a[4], int(a[5]), [int(x) for x in a[6:]])
    elif a == ["check"]:
        for w in CHECKS:
            n, bad, fields = check(which=w)
            print(f"coupled record {key_of(*w[0])!r} against he_2p_ver_pe_tail's {w[1]!r}: {n} rows, {len(bad)} differ; "
                  f"fields differing: {fields or 'none'}")
    elif a == ["steps"]:
        print_steps()
    elif a == ["costs"]:
        print_costs()
    else:
        raise SystemExit(__doc__)
