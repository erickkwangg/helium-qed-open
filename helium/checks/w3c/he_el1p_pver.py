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
      python helium/checks/w3c/he_el1p_pver.py de        (run 115: 3De on three bases of r2x, DE_BASES and DE_PAIRS;
                                                          output he_el1p_pver_de_output.txt; NOTES.md section 131)

Run 115 added 3De (DE_BASES: the bases of run 99's and 100's stored coupled 3De records at omega 2, whose Phi(2) cases
`check` now also compares, and the one-set kind at omega_ch 3), the reader `de`, and a channel filter in `costs` (run
114's output is its 3Pe records').

Run 116 added 3S, the channel with the 2³S pole (NOTES.md section 132): s_basis (he_2p_ver_s_tail's bases,
he_2p_pwf_cap.chan_for_cap at the variant's limits, variant words "[extraN ]cap+R[ amaxA][ cmaxC]"); in `channel` the
2³S state s and E_s from H and S alone (he_2p_verk.channel_data with approx_s, as he_2p_ver_s_tail.build), so once per
build; in `attach` the 3S sources (he_2p_ver.sources), c = s^T b, b_perp and k0 = E(Phi) - E_s; in `rows` he_2p_ver_lnk.
rows's 3S record (the full row "S" with the pole, "S smooth", k0, alpha W_S/N and beta W_S/N; and E_s). `check` also
compares Phi(2) on S_BASES' two omega 2 bases with run 101's stored records in he_2p_ver_s_tail_rows.json. Reader `s`
(S_BASES, S_PAIRS; output he_el1p_pver_s_output.txt): lin_rec puts each record through the draft estimator with its own
pole alpha'/(k0 - k) + beta'/(k0 - k)^2 in closed form (he_el1p.estimate's poles), so a step is a difference of lin_rec.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_pver.py build S OMEGA_CH LADDER "extra1 cap+1 cmax2" WORKERS OMEGA_PHI [...]
      python helium/checks/w3c/he_el1p_pver.py s         (run 116's reader)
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
    raise ValueError("channels S, Pe, De")


def s_words(variant):
    """Run 116: a 3S variant in he_2p_ver_s_tail's key words, "[extraN ]cap+R[ amaxA][ cmaxC]" (spaces or commas):
    (extra, raise, amax, cmax)."""
    extra, raise_, amax, cmax = 0, None, 1, 1
    for w in variant.replace(",", " ").split():
        if w.startswith("extra") and w[5:].isdigit():
            extra = int(w[5:])
        elif w.startswith("cap+"):
            raise_ = int(w[4:])
        elif w.startswith("amax"):
            amax = int(w[4:])
        elif w.startswith("cmax"):
            cmax = int(w[4:])
        else:
            raise ValueError(f"3S variant word {w!r}")
    if raise_ is None:
        raise ValueError("a 3S variant needs cap+R")
    return extra, raise_, amax, cmax


def s_basis(omega_ch, ladder, variant):
    """Run 116: P_ver's 3S basis at omega_ch as he_2p_ver_s_tail.build makes it (he_2p_pwf_cap.chan_for_cap at the
    variant's limits, steep pairs of the ladder)."""
    import he_2p_channels as Cm
    import he_2p_pwf as pw
    import he_2p_pwf_cap as cap
    import he_2p_ver_pe as vpe
    ver = _mods()[2]
    vpe.install()
    steep = pw.LADDERS[ladder] if ladder and ladder != "none" else ()
    extra, raise_, amax, cmax = s_words(variant)
    original = Cm.chan_for
    with cap.Swapped(raise_, amax, cmax):
        basis = Cm.chan_for(omega_ch, ver.SETS, extra, steep=steep)["S"]
    assert Cm.chan_for is original
    return basis


def channel(L, omega_ch, ladder="r2xa", variant="base", workers=1, prec=None, basis=None):
    """Channel L's Phi-independent matrices: H, S exact and in arb, HB0, Qm, Sm (he_2p_verk.channel_data's steps)."""
    vk, vd, ver, C, dp, hv, hp, ea = _mods()
    prec = vk.PREC if prec is None else prec
    mp.mp.dps = ea.DPS
    t0 = time.time()
    dp.hb.install()
    vd.all_terms((1, 2, 3))
    if basis is None:
        basis = s_basis(omega_ch, ladder, variant) if L == "S" else basis_of(L, omega_ch, ladder, variant)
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
               "Hx": H, "Sx": S, "H": flint.arb_mat(H), "S": flint.arb_mat(S), "HB0": HB0, "Qm": Qm, "Sm": Sm,
               "workers": workers}
        if L == "S":
            # run 116: channel_data's 2³S state with approx_s (he_2p_ver_s_tail.build), which needs only H and S
            from fractions import Fraction
            import he_2p_pk_approx as pka
            from solver import lowest_eigenvalue
            _, u = lowest_eigenvalue(H, S, Fraction(-2176, 1000), prec=prec)
            sv = u * (1 / (u.transpose() * out["S"] * u)[0, 0].sqrt())
            sv = pka.refine(out["H"], out["S"], sv)
            out["s"] = sv
            out["Es"] = (sv.transpose() * out["H"] * sv)[0, 0]
            out["Ss"] = out["S"] * sv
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
        if L == "S":
            _, qr = ver.sources(basis, ver.div_phi(ph["vec"]), ch.get("workers", 1))
        elif L == "Pe":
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
        if L == "S":
            # run 116: channel_data's pole data, the state s from the channel build
            sv = ch["s"]
            d["s"], d["Es"] = sv, ch["Es"]
            d["k0"] = Ea - ch["Es"]
            d["c"] = (sv.transpose() * d["b"])[0, 0]
            d["Ss"] = ch["Ss"]
            d["bperp"] = d["b"] - d["Ss"] * d["c"]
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
        if L == "S":
            k0 = d["k0"]
            sp = vk.SPole(d, Ea, k0, hb)
            out["k0"] = k0.mid().str(20, radius=False)
            out["alpha W_S/N"] = (W * sp.alpha / Na).mid().str(16, radius=False)
            out["beta W_S/N"] = (W * sp.beta / Na).mid().str(16, radius=False)
            out["E_s"] = d["Es"].mid().str(25, radius=False)
        z = d["S"].solve(d["b"], algorithm="approx")
        cl = W * (d["b"].transpose() * z)[0, 0] / (2 * Na)
        al = 2 * W * ((d["q"].transpose() * z)[0, 0] - (z.transpose() * d["QBE"] * z)[0, 0]) / Na
        out["c_L"] = {L: cl.mid().str(20, radius=False)}
        out["a_L"] = {L: al.mid().str(20, radius=False)}
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            if L == "S":
                t = k - k0
                sm = W * sp.smooth(k) / Na
                table.append({"k": kstr, "S smooth": sm.mid().str(25, radius=False),
                              "S": (sm + W * (sp.beta / (t * t) + sp.alpha / t) / Na).mid().str(25, radius=False)})
                continue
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


# Run 115: P_ver's 3De rows on r2x: the two omega_ch 2 bases of run 99's and 100's stored coupled 3De records
# (he_2p_ver_pe_tail's build_de: the set (5, 3/5) alone, 365 functions; all four sets of the draft's 3De basis, 425),
# and the one-set kind at omega_ch 3 (731), which has no stored record
DE_BASES = (("De", 2, "r2x", "set:5,3/5@2"),
            ("De", 2, "r2x", "set:5,3/5@2+set:5,2@2+set:5/4,2@2+set:5/2,2@2"),
            ("De", 3, "r2x", "set:5,3/5@3"))
# the pairs the reader compares: (a, b, what the step a -> b is)
DE_PAIRS = ((0, 1, "the set step one set -> four sets at omega_ch 2"),
            (0, 2, "the channel step omega_ch 2 -> 3 of the one-set kind"))

# the coupled cases (omega_Phi = omega_ch) of this file's records against run 99's stored records (rows_one's)
CHECKS = ((("Pe", 2, 2, "r2xa", "base"), "Pe 2 r2xa base G12"),
          (("Pe", 4, 4, "r2xa", "set:5,3/5@4+set:5,2@4+set:5/4,2@4"), "Pe 4 r2xa set:5,3/5@4+set:5,2@4+set:5/4,2@4 G12")) \
    + tuple(((L, och, och, lad, var), f"{L} {och} {lad} {var} G12") for L, och, lad, var in DE_BASES[:2])


# Run 116: P_ver's 3S rows on r2xa (he_2p_ver_s_tail's kinds): the two omega_ch 2 bases of run 101's stored coupled
# records "S 2 r2xa cap+1 cmax2 G12" (336 functions) and "S 2 r2xa extra1 cap+1 cmax2 G12" (366; the draft's 3S kind,
# NOTES.md section 128), and the draft's kind at omega_ch 3 (598), which has no stored record
S_STORED = os.path.join(HERE, "he_2p_ver_s_tail_rows.json")
S_BASES = (("S", 2, "r2xa", "cap+1 cmax2"),
           ("S", 2, "r2xa", "extra1 cap+1 cmax2"),
           ("S", 3, "r2xa", "extra1 cap+1 cmax2"),
           ("S", 3, "r2xa", "cap+1 cmax2"))           # after run 116's first push: Phi(6) and Phi(7) only
S_PAIRS = ((0, 1, "the extra step 0 -> 1 (one more power on Phi's own sets) at omega_ch 2"),
           (1, 2, "the channel step omega_ch 2 -> 3 of the draft's kind (extra1 cap+1 cmax2)"),
           (3, 2, "the extra step 0 -> 1 at omega_ch 3"),
           (0, 3, "the channel step omega_ch 2 -> 3 of the kind cap+1 cmax2"))
S_CHECKS = tuple(((L, och, och, lad, var), f"{L} {och} {lad} {var} G12") for L, och, lad, var in S_BASES[:2])
POLE_FIELDS = ("k0", "alpha W_S/N", "beta W_S/N")


def check(path=OUT, stored=STORED, which=CHECKS[0]):
    """One coupled case against he_2p_ver_pe_tail's stored record (run 116: he_2p_ver_s_tail's for 3S, with the pole's
    k0, alpha and beta): (number of rows, rows differing, fields differing)."""
    mine = json.load(open(path))[key_of(*which[0])]
    if which[0][0] == "S" and stored == STORED:
        stored = S_STORED
    ref = json.load(open(stored))[which[1]]
    names = ("E", "<H_B>", "<P^2>", "c_L", "a_L", "sizes") + (POLE_FIELDS if which[0][0] == "S" else ())
    fields = [f for f in names if mine[f] != ref[f]]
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


def costs(path=OUT, chans=("Pe",)):
    """Per record of this file in the channels chans: functions n, the 52 nodes' solves (seconds rows - seconds attach)
    per node, with the least-squares exponent of time per node against n, and that law's time for the draft's P_ver
    sizes (estimates; one process, the solves in sequence as he_2p_ver_pe.rows_one does them). Run 114's output
    (he_el1p_pver_costs_output.txt) is the 3Pe records' (chans=("Pe",)); run 115's 3De records are read by print_de."""
    mp.mp.dps = 30
    pts = []
    for key, r in sorted(records(path, stored=None).items()):
        if r["chan"] not in chans:
            continue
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


def de_records(path=OUT, bases=DE_BASES):
    """Run 115's 3De records, per basis of bases: {omega_Phi: record}."""
    allr = json.load(open(path))
    return [{r["omega_phi"]: r for r in allr.values()
             if r["chan"] == L and r["omega_ch"] == och and r["ladder"] == lad and r["variant"] == var}
            for L, och, lad, var in bases]


def de_pair(ra, rb):
    """Two bases' records {omega_Phi: record} (a the smaller): on the Phi's common to both, the Phi steps (Lin) on each
    and their separability (Lin on b minus Lin on a, an I1 value), and the step a -> b at each Phi (Lin, an I1 value
    apart from its Delta c_De, which enters as gap x K; run 99's step table beside it)."""
    mp.mp.dps = 40
    oms = sorted(set(ra) & set(rb))
    phi_steps = [[(p, q, lin({k: _Y(rs[q])[k] - _Y(rs[p])[k] for k in _Y(rs[p])}),
                   mp.mpf(rs[q]["c_L"]["De"]) - mp.mpf(rs[p]["c_L"]["De"])) for p, q in zip(oms[:-1], oms[1:])]
                 for rs in (ra, rb)]
    sep = separability({om: ra[om] for om in oms}, {om: rb[om] for om in oms})
    fixed = []
    for om in oms:
        ya, yb = _Y(ra[om]), _Y(rb[om])
        s = step(ra[om], rb[om])
        fixed.append((om, lin({k: yb[k] - ya[k] for k in ya}), s["dc"], s))
    return {"oms": oms, "phi_steps": phi_steps, "sep": sep, "fixed": fixed}


def print_de(path=OUT, bases=DE_BASES, pairs=DE_PAIRS):
    mp.mp.dps = 40
    recs = de_records(path, bases)
    oms = sorted(set().union(*[set(r) for r in recs]))
    ex = exact_c(oms, "De")
    print("W3c run 115: P_ver's 3De rows with Phi(2) to Phi(7) on three bases of r2x, with Phi's omega decoupled from the "
          "channel basis's (he_el1p_pver_rows.json; NOTES.md section 131). Lin: the draft estimator (he_el1p.estimate, "
          "G(12), EFGHI+d on (300, 1e4), K = 1e4) on a step of Y = k [p_De - c_De] with every constant 0. Estimates.")
    pts, slope, pre, _ = costs(path)
    for (L, och, lad, var), rs in zip(bases, recs):
        if not rs:
            print(f" {L} at omega_ch {och} on {lad} {var}: no record")
            continue
        n = rs[min(rs)]["sizes"][L]
        print(f" {L} at omega_ch {och} on {lad} {var} ({n} functions):")
        gaps = {}
        for om in sorted(rs):
            r = rs[om]
            gaps[om] = ex[om] - mp.mpf(r["c_L"][L])
            per = (r["seconds rows"] - r["seconds attach"]) / len(r["rows"])
            print(f"   Phi({om}): c_De {r['c_L'][L]}, c_De(Phi) {mp.nstr(ex[om], 20)}, gap {mp.nstr(gaps[om], 5)}, a_De "
                  f"{mp.nstr(mp.mpf(r['a_L'][L]), 6)}; Phi {r['seconds phi']} s, sources {r['seconds attach']} s, solves "
                  f"{per:.3f} s per node")
        g = list(gaps.values())
        print(f"   gap across Phi: max/min {mp.nstr(max(g) / min(g), 4)}; build {rs[min(rs)]['seconds channel']} s; "
              f"run 114's 3Pe solve law {mp.nstr(pre * mp.mpf(n) ** slope, 3)} s per node")
    pe = {r["omega_phi"]: r for r in json.load(open(path)).values()
          if r["chan"] == "Pe" and r["omega_ch"] == 2 and r["ladder"] == "r2xa"
          and r["variant"] == "set:5,3/5@2+set:5,2@2+set:5/4,2@2"}
    for ia, ib, what in pairs:
        ra, rb = recs[ia], recs[ib]
        if len(set(ra) & set(rb)) < 2:
            print(f" {what}: fewer than two common Phi")
            continue
        d = de_pair(ra, rb)
        na, nb = ra[min(ra)]["sizes"]["De"], rb[min(rb)]["sizes"]["De"]
        print(f" {what} ({na} -> {nb} functions):")
        print("  Phi steps (Lin; not an I1 value alone, the constants' change is not subtracted) on a and b; b - a is an "
              "I1 value (separability):")
        for (p, q, la, dca), (_, _, lb, dcb), s in zip(d["phi_steps"][0], d["phi_steps"][1], d["sep"]):
            print(f"   Phi {p} -> {q}: Lin {mp.nstr(la, 6)} vs {mp.nstr(lb, 6)}, b - a {mp.nstr(s['lin b - a'], 6)} "
                  f"({mp.nstr(100 * abs(s['lin b - a'] / lb), 3)} % of b); Delta c_De {mp.nstr(dca, 5)} vs "
                  f"{mp.nstr(dcb, 5)}")
        lb = [x[2] for x in d["phi_steps"][1]]
        if len(lb) > 1:
            print("   ratio of successive Phi steps on b: "
                  + ", ".join(f"{mp.nstr(lb[i] / lb[i + 1], 4)}" for i in range(len(lb) - 1)))
        if set(d["oms"]) <= set(pe):
            out = []
            for (p, q, l_de, _) in d["phi_steps"][1]:
                l_pe = lin({k: _Y(pe[q])[k] - _Y(pe[p])[k] for k in _Y(pe[p])})
                out.append(f"{p} -> {q}: {mp.nstr(l_de / l_pe, 4)}")
            print("   b's Phi steps over 3Pe's on run 114's omega_ch 2 three-set r2xa basis (Lin): " + "; ".join(out))
        print("  the step a -> b at fixed Phi (Lin, an I1 value apart from Delta c_De; run 99's step table beside it: "
              "G(12) below 1e4, EFGHI on (300, 1e4)):")
        for om, l, dc, s in d["fixed"]:
            print(f"   Phi({om}): Lin {mp.nstr(l, 6)}, Delta c_De {mp.nstr(dc, 5)}, Lin/Delta c {mp.nstr(l / dc, 4)}; "
                  f"below {mp.nstr(s['below'], 6)}, EFGHI total {mp.nstr(s['total'], 6)}")
        ls = [x[1] for x in d["fixed"] if x[0] >= 3]
        if len(ls) > 1:
            print(f"   from Phi(3) on: Lin {mp.nstr(min(ls), 6)} to {mp.nstr(max(ls), 6)} (max/min "
                  f"{mp.nstr(max(ls) / min(ls), 4)})")
    return recs


# ---------------------------------------------------------------- run 116: the 3S channel, with its 2³S pole

def pole_of(r):
    """A 3S record's 2³S pole in section 48's convention, alpha'/(k0 - k) + beta'/(k0 - k)^2 (he_2p_verk's docstring:
    alpha' = -alpha W_S/N, beta' = beta W_S/N): (alpha', beta', k0)."""
    return -mp.mpf(r["alpha W_S/N"]), mp.mpf(r["beta W_S/N"]), mp.mpf(r["k0"])


def lin_rec(r):
    """The draft estimator (he_el1p.estimate: G(12), EFGHI+d on (300, 1e4), K = 1e4, every constant 0) on one record's
    Y = k [p_L - c_L] (its own c_L). For 3S the full row carries the pole and the smooth row is
    Y - k [alpha'/(k0 - k) + beta'/(k0 - k)^2], with Q_pole in closed form at the record's own k0 (section 129's
    draft). Linear in the rows, so a step a -> b is lin_rec(b) - lin_rec(a) (for Pe and De, lin of Delta Y). Alone it
    is not an I1 value (Phi's constants are not subtracted)."""
    import he_el1p as e1
    mp.mp.dps = 40
    W = e1.grid()
    zero = {n: mp.mpf(0) for n in ("A1", "B1", "C1", "D1")}
    L = r["chan"]
    c = mp.mpf(r["c_L"][L])
    if L != "S":
        y = _Y(r)
        return e1.estimate({k: (y[k], y[k]) for k in W}, zero)["I1"]
    al, be, k0 = pole_of(r)
    rows_ = {}
    for e in r["rows"]:
        if e["k"] not in W:
            continue
        k = mp.mpf(e["k"])
        full = k * (mp.mpf(e["S"]) - c)
        smooth = k * (mp.mpf(e["S smooth"]) - c)
        rows_[e["k"]] = (full, smooth)
    out = e1.estimate(rows_, zero, poles=[(al, be, k0)])
    return out["I1"], out["Q_pole"]


def s_records(path=OUT, bases=S_BASES):
    allr = json.load(open(path)) if os.path.exists(path) else {}
    return [{r["omega_phi"]: r for r in allr.values()
             if r["chan"] == L and r["omega_ch"] == och and r["ladder"] == lad and r["variant"] == var}
            for L, och, lad, var in bases]


def s_pair(ra, rb):
    """As de_pair, through lin_rec (the pole at each record's own k0): the Phi steps on a and b, b - a (an I1 value:
    the two channel bases' disagreement on the Phi step), and the step a -> b at fixed Phi with its Q_pole share."""
    oms = sorted(set(ra) & set(rb))
    la = {om: lin_rec(ra[om]) for om in oms}
    lb = {om: lin_rec(rb[om]) for om in oms}
    phi_steps = []
    for p, q in zip(oms[:-1], oms[1:]):
        sa, sb = la[q][0] - la[p][0], lb[q][0] - lb[p][0]
        dca = mp.mpf(ra[q]["c_L"]["S"]) - mp.mpf(ra[p]["c_L"]["S"])
        dcb = mp.mpf(rb[q]["c_L"]["S"]) - mp.mpf(rb[p]["c_L"]["S"])
        phi_steps.append({"step": (p, q), "lin a": sa, "lin b": sb, "lin b - a": sb - sa, "dc a": dca, "dc b": dcb})
    fixed = []
    for om in oms:
        s_ = step(ra[om], rb[om])
        fixed.append({"omega_phi": om, "lin": lb[om][0] - la[om][0], "Q_pole": lb[om][1] - la[om][1], "dc": s_["dc"],
                      "old": s_})
    return {"oms": oms, "phi_steps": phi_steps, "fixed": fixed}


def print_s(path=OUT, bases=S_BASES, pairs=S_PAIRS):
    mp.mp.dps = 40
    recs = s_records(path, bases)
    oms = sorted(set().union(*[set(r) for r in recs]))
    ex = exact_c(oms, "S")
    print("W3c run 116: P_ver's 3S rows (with the 2³S pole) with Phi(2) to Phi(7) on three bases of r2xa, Phi's omega "
          "decoupled from the channel basis's (he_el1p_pver_rows.json; NOTES.md section 132). Lin: the draft estimator "
          "(he_el1p.estimate, G(12), EFGHI+d on (300, 1e4), K = 1e4, every constant 0) on Y = k [p_S - c_S], the pole "
          "alpha'/(k0 - k) + beta'/(k0 - k)^2 in closed form at each record's own k0. Estimates.")
    for (L, och, lad, var), rs in zip(bases, recs):
        if not rs:
            print(f" {L} at omega_ch {och} on {lad} {var}: no record")
            continue
        n = rs[min(rs)]["sizes"][L]
        print(f" {L} at omega_ch {och} on {lad} {var} ({n} functions; E_s {rs[min(rs)]['E_s'][:22]}):")
        gaps = {}
        for om in sorted(rs):
            r = rs[om]
            gaps[om] = ex[om] - mp.mpf(r["c_L"][L])
            al, be, k0 = pole_of(r)
            per = (r["seconds rows"] - r["seconds attach"]) / len(r["rows"])
            print(f"   Phi({om}): c_S {r['c_L'][L]}, gap {mp.nstr(gaps[om], 5)}, a_S {mp.nstr(mp.mpf(r['a_L'][L]), 6)}; "
                  f"k0 {mp.nstr(k0, 12)}, alpha' {mp.nstr(al, 10)}, beta' {mp.nstr(be, 10)}; Phi {r['seconds phi']} s, "
                  f"sources {r['seconds attach']} s, solves {per:.3f} s per node")
        g = list(gaps.values())
        print(f"   gap across Phi: max/min {mp.nstr(max(g) / min(g), 4)}; build {rs[min(rs)]['seconds channel']} s")
    for ia, ib, what in pairs:
        ra, rb = recs[ia], recs[ib]
        if len(set(ra) & set(rb)) < 1:
            print(f" {what}: no common Phi")
            continue
        d = s_pair(ra, rb)
        na, nb = ra[min(ra)]["sizes"]["S"], rb[min(rb)]["sizes"]["S"]
        print(f" {what} ({na} -> {nb} functions):")
        print("  Phi steps (Lin; not an I1 value alone) on a and b; b - a is an I1 value (separability):")
        for x in d["phi_steps"]:
            p, q = x["step"]
            print(f"   Phi {p} -> {q}: Lin {mp.nstr(x['lin a'], 6)} vs {mp.nstr(x['lin b'], 6)}, b - a "
                  f"{mp.nstr(x['lin b - a'], 6)} ({mp.nstr(100 * abs(x['lin b - a'] / x['lin b']), 3)} % of b); "
                  f"Delta c_S {mp.nstr(x['dc a'], 5)} vs {mp.nstr(x['dc b'], 5)}")
        print("  the step a -> b at fixed Phi (Lin, an I1 value apart from Delta c_S; its Q_pole share; run 99's step "
              "table beside it: G(12) below 1e4, EFGHI on (300, 1e4), on the full rows):")
        for x in d["fixed"]:
            print(f"   Phi({x['omega_phi']}): Lin {mp.nstr(x['lin'], 6)} (Q_pole {mp.nstr(x['Q_pole'], 6)}), Delta c_S "
                  f"{mp.nstr(x['dc'], 5)}; below {mp.nstr(x['old']['below'], 6)}, EFGHI total "
                  f"{mp.nstr(x['old']['total'], 6)}")
        ls = [x["lin"] for x in d["fixed"] if x["omega_phi"] >= 4]
        if len(ls) > 1:
            print(f"   from Phi(4) on: Lin {mp.nstr(min(ls), 6)} to {mp.nstr(max(ls), 6)} (max/min "
                  f"{mp.nstr(max(ls) / min(ls), 4)})")
    return recs


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "build" and len(a) >= 7:
        print(f"W3c (runs 114 to 116), he_el1p_pver.py {' '.join(a)}: P_ver's {a[1]} channel with Phi's omega decoupled "
              "(NOTES.md sections 130 to 132; estimates)", flush=True)
        build(a[1], int(a[2]), a[3], a[4], int(a[5]), [int(x) for x in a[6:]])
    elif a == ["check"]:
        for w in CHECKS + S_CHECKS:
            n, bad, fields = check(which=w)
            src = "he_2p_ver_s_tail" if w[0][0] == "S" else "he_2p_ver_pe_tail"
            print(f"coupled record {key_of(*w[0])!r} against {src}'s {w[1]!r}: {n} rows, {len(bad)} differ; "
                  f"fields differing: {fields or 'none'}")
    elif a == ["steps"]:
        print_steps()
    elif a == ["costs"]:
        print_costs()
    elif a == ["de"]:
        print_de()
    elif a == ["s"]:
        print_s()
    else:
        raise SystemExit(__doc__)
