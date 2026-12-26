"""P_ver's ³Pᵉ part of 2³P alone, on denser or other channel ladders (W3c run 82; NOTES.md section 98). Blind to the
lead (section 0). Every value on a finite basis is an estimate; nothing is compared with the lead's or a published
value. No integral over k, no value of E_L1, no QED number.

Why: run 81 (he_2p_ver_lnk.py, section 97) found that on r2x (ratio 2, kappa 10 to 40 960) and r2xx (the same carried
on to 655 360) P_ver's ³S part follows -B1/9 k^(-3/2) with no ln k/k^2 term, while no fit form holds for the ³Pᵉ part
beyond k = 10^4, and r2x and r2xx agree to 5e-9, so the ladder's top is not the cause. Per (2L + 1)/9 share the two
parts agree to 1e-4 up to k ~ 10^3, and then Y_Pe/share falls below Y_S/share by an amount that grows about as k^0.4
(this file's `compare`). This builds the ³Pᵉ channel alone (he_2p_verk.channel_data with channels=("Pe",): no pole)
on a ladder twice as dense at the same top, "halfx" (rule HE2P-E2's main ladder `half`, ratios 1.5 and 4/3, carried
on to 40 960: 25 exponents against r2x's 13), so that a change of the ³Pᵉ rows between r2x and halfx is the density's.

Per channel, as he_2p_ver_lnk: p_L(k) = W_L F_L(k)/N, c_L = W_L b^T S^-1 b/(2N), a_L = 2 W_L (q^T S^-1 b -
b^T S^-1 QB S^-1 b)/N, Y_L = k [p_L - c_L], W_L = k Y_L; rows are stored in he_2p_ver_lnk_rows.json under
"OMEGA LADDER" (only "Pe"), so `he_2p_ver_lnk.py fit OMEGA LADDER` fits them by run 81's forms.

Run 83 (section 99): rows_one(..., L) builds ³Pᵉ or ³Dᵉ alone (rows_pe is rows_one with L = "Pe"); `drows` builds the ³Dᵉ
part and merges it into the stored record of the same omega and ladder; ladder "r2xlo" is r2x plus halfx's half-steps 15
to 480 only.

Run 84 (section 100): ladder "r2xq" is r2xa plus 12, 18, 25, 35, 50 and 70, a second density step at the ladder's bottom.

Run 85 (section 101): ladder "r2xxa" is r2xa carried on to 655 360 (r2xx plus 15, 30, 60), a top step on the dense
bottom; `srows ... approx` refines the ³S channel's 2³S vector by approximate solves (he_2p_pk_approx.refine).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_pe.py rows [OMEGA [LADDER [WORKERS]]]   (default 4 halfx 3)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_pe.py drows [OMEGA [LADDER [WORKERS]]]  (³Dᵉ; 4 halfx 3)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_pe.py srows [OMEGA [LADDER [WORKERS [approx]]]]  (³S, merged)
      python helium/checks/w3c/he_2p_ver_pe.py compare [OMEGA [LADDER [BASE]]]                  (default 4 halfx r2x)
      python helium/checks/w3c/he_2p_ver_pe.py band [OMEGA [PART [FULL [BASE [L]]]]]    (default 4 r2xlo halfx r2x Pe)
      python helium/checks/w3c/he_2p_ver_pe.py second [OMEGA [FINE [MID [BASE [L]]]]]  (default 4 r2xq r2xa r2x Pe)
      python helium/checks/w3c/he_2p_ver_pe.py top [OMEGA [L]]                                     (default 4 Pe)
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_verk as vk  # noqa: E402
import he_2p_ver_lnk as vl  # noqa: E402

LADDERS = {"halfx": ("10", "15", "20", "30", "40", "60", "80", "120", "160", "240", "320", "480", "640", "960", "1280",
                     "1920", "2560", "3840", "5120", "7680", "10240", "15360", "20480", "30720", "40960"),
           # run 83: r2x plus halfx's half-steps of the lower band only (15 to 480), to see where the density step acts
           "r2xlo": ("10", "15", "20", "30", "40", "60", "80", "120", "160", "240", "320", "480", "640", "1280", "2560",
                     "5120", "10240", "20480", "40960"),
           # run 83: the lower band split in two, r2x plus the half-steps 15, 30, 60 only or 120, 240, 480 only
           "r2xa": ("10", "15", "20", "30", "40", "60", "80", "160", "320", "640", "1280", "2560", "5120", "10240", "20480",
                    "40960"),
           "r2xb": ("10", "20", "40", "80", "120", "160", "240", "320", "480", "640", "1280", "2560", "5120", "10240",
                    "20480", "40960"),
           # run 84: a second density step at the bottom, r2xa plus 12, 18, 25, 35, 50 and 70 (near the geometric
           # midpoints of 10, 15, 20, 30, 40, 60, 80: ratios 1.11 to 1.25 up to 80, then r2x's 2)
           "r2xq": ("10", "12", "15", "18", "20", "25", "30", "35", "40", "50", "60", "70", "80", "160", "320", "640",
                    "1280", "2560", "5120", "10240", "20480", "40960"),
           # run 85: a top step on the dense bottom, r2xa carried on to 655 360 as r2xx is r2x (r2xx plus 15, 30, 60)
           "r2xxa": ("10", "15", "20", "30", "40", "60", "80", "160", "320", "640", "1280", "2560", "5120", "10240",
                     "20480", "40960", "81920", "163840", "327680", "655360")}


def install():
    import he_2p_pwf as pw
    import he_2p_pwf_gap as pg
    pg.install()
    for name, lad in LADDERS.items():
        pw.LADDERS.setdefault(name, lad)


def rows_pe(omega=4, ladder="halfx", workers=3, ks=vl.KS, prec=vk.PREC, others=None):
    """The ³Pᵉ part's rows p_Pe(k) at the nodes ks, with c_Pe and a_Pe, in he_2p_ver_lnk's row format."""
    return rows_one(omega, ladder, workers, "Pe", ks, prec, others)


def rows_one(omega=4, ladder="halfx", workers=3, L="Pe", ks=vl.KS, prec=vk.PREC, others=None):
    """Channel L's part p_L(k) alone (L = "Pe" or "De", the channels without the 2³S pole) at the nodes ks, with c_L
    and a_L, in he_2p_ver_lnk's row format (run 83 made run 82's ³Pᵉ code take L; "Pe" runs exactly as before)."""
    if L not in ("Pe", "De"):
        raise ValueError("rows_one builds the pole-free channels only (³S: he_2p_ver_lnk.rows)")
    install()
    t0 = time.time()
    data = vk.channel_data(omega, ladder, workers, prec=prec, channels=(L,), others=others)
    E, N, p2, hb_av = data["E"], data["N"], data["<P^2>"], data["<H_B>"]
    label = ladder if others is None else ladder + "+" + ",".join(others)
    out = {"omega": omega, "ladder": label, "sizes": {L: d["n"] for L, d in data["ch"].items()},
           "E": mp.nstr(E, 20), "<H_B>": mp.nstr(hb_av, 16), "<P^2>": mp.nstr(p2, 16), "seconds build": data["seconds"]}
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ea, hb, Na = vk._a(E), vk._a(hb_av), vk._a(N)
        d = data["ch"][L]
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
            print(f"  k {kstr:>7}: {L} {mp.nstr(mp.mpf(table[-1][L]), 14)}", flush=True)
        out["rows"] = table
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    return out


def store_merged(dr, L):
    """Store channel L's rows `dr` (rows_one's format) into he_2p_ver_lnk_rows.json: merged into the record of the same
    omega and ladder if one exists (its other channels untouched; the k nodes must match), else as a new record."""
    allr = json.load(open(vl.OUT)) if os.path.exists(vl.OUT) else {}
    key = f"{dr['omega']} {dr['ladder']}"
    if key not in allr:
        vl.store(dr)
        return dr
    r = allr[key]
    assert [e["k"] for e in r["rows"]] == [e["k"] for e in dr["rows"]], "the k nodes differ"
    assert r["E"] == dr["E"] and r["<P^2>"] == dr["<P^2>"], "another Phi"
    for name in ("sizes", "c_L", "a_L"):
        r[name][L] = dr[name][L]
    for e, ed in zip(r["rows"], dr["rows"]):
        e[L] = ed[L]
    r[f"seconds {L}"] = {"build": dr["seconds build"], "all": dr["seconds"]}
    vl.store(r)
    return r


def y_share(r, L):
    """{k: Y_L(k)/share_L} at the stored nodes k >= 10, Y_L = k [p_L - c_L]."""
    mp.mp.dps = 30
    cL = mp.mpf(r["c_L"][L])
    return {e["k"]: mp.mpf(e["k"]) * (mp.mpf(e[L]) - cL) / vl.SHARE[L] for e in r["rows"]
            if L in e and mp.mpf(e["k"]) >= 10}


def compare(omega=4, ladder="halfx", base="r2x"):
    """Per node: Y_Pe/share on `ladder` and on `base`, their difference, and the ³S part's Y_S/share on `base` (run 81's
    rows), so that (Pe - S) per share shows where the ³Pᵉ part leaves the ³S part's form on each ladder."""
    allr = json.load(open(vl.OUT))
    ra, rb = allr[f"{omega} {ladder}"], allr[f"{omega} {base}"]
    ya, yb, ys = y_share(ra, "Pe"), y_share(rb, "Pe"), y_share(rb, "S")
    out = []
    for k in ya:
        if k in yb and k in ys:
            out.append((k, ya[k], yb[k], ya[k] - yb[k], yb[k] - ys[k], ya[k] - ys[k]))
    return ra, rb, out


def step(omega=4, ladder="halfx", base="r2x", L="Pe", kmax=10000):
    """The change of channel L's part of k P_ver,N (with <P^2>_N, so Y_L = k [p_L - c_L]) from `base` to `ladder`:
    the points (k, Y_L[ladder] - Y_L[base]) and their trapezoid integral over [0, kmax] on the common nodes (as
    he_2p_lnk_refit.offset_pair; an estimate of the change of I1's rows below kmax, crude below k = 100)."""
    import he_2p_lnk_refit as rf
    mp.mp.dps = 30
    allr = json.load(open(vl.OUT))
    ra, rb = allr[f"{omega} {ladder}"], allr[f"{omega} {base}"]
    ca, cb = mp.mpf(ra["c_L"][L]), mp.mpf(rb["c_L"][L])
    bk = {e["k"]: e for e in rb["rows"]}
    pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * ((mp.mpf(e[L]) - ca) - (mp.mpf(bk[e["k"]][L]) - cb)))
           for e in ra["rows"] if L in e and e["k"] in bk]
    return pts, rf.trapezoid([(k, y) for k, y in pts if k <= kmax])


def band(omega=4, part="r2xlo", full="halfx", base="r2x", L="Pe", kmax=10000):
    """Run 83: how much of the density step base -> full (section 98) a ladder `part` between them already takes. Per
    common node k >= 10: d_part = Y_L[part] - Y_L[base] and d_full = Y_L[full] - Y_L[base] (Y_L = k [p_L - c_L], each
    ladder's own c_L, as step()), and their ratio; and the trapezoid integrals of both over [0, kmax] (step()'s)."""
    pa, ia = step(omega, part, base, L, kmax)
    pf, i_f = step(omega, full, base, L, kmax)
    dp = {k: y for k, y in pa}
    tab = [(k, dp[k], y, dp[k] / y if y else None) for k, y in pf if k in dp and k >= 10]
    return tab, ia, i_f


def second(omega=4, fine="r2xq", mid="r2xa", base="r2x", L="Pe", kmax=10000):
    """Run 84: a second density step at the ladder's bottom. Per common node k >= 10: d1 = Y_L[mid] - Y_L[base] (the
    first step, section 99's r2x -> r2xa), d2 = Y_L[fine] - Y_L[mid] (the second) and d2/d1, with each ladder's own c_L
    (step()); and the trapezoid integrals of both over [0, kmax]."""
    p1, i1 = step(omega, mid, base, L, kmax)
    p2, i2 = step(omega, fine, mid, L, kmax)
    d1 = {k: y for k, y in p1}
    tab = [(k, d1[k], y, y / d1[k] if d1[k] else None) for k, y in p2 if k in d1 and k >= 10]
    return tab, i1, i2


def top(omega=4, L="Pe", kmax=10000):
    """Run 85: the ladder's top step 40 960 -> 655 360 on the sparse bottom (r2x -> r2xx, run 81) and on the dense
    bottom (r2xa -> r2xxa). Per common node k >= 10: both changes of Y_L (each ladder's own c_L, step()) and their
    ratio dense/sparse; and both trapezoid integrals over [0, kmax]."""
    ps, i_s = step(omega, "r2xx", "r2x", L, kmax)
    pd, i_d = step(omega, "r2xxa", "r2xa", L, kmax)
    sp = {k: y for k, y in ps}
    tab = [(k, sp[k], y, y / sp[k] if sp[k] else None) for k, y in pd if k in sp and k >= 10]
    return tab, i_s, i_d


def main(argv):
    if argv and argv[0] == "second":
        om = int(argv[1]) if len(argv) > 1 else 4
        fine = argv[2] if len(argv) > 2 else "r2xq"
        mid = argv[3] if len(argv) > 3 else "r2xa"
        base = argv[4] if len(argv) > 4 else "r2x"
        L = argv[5] if len(argv) > 5 else "Pe"
        tab, i1, i2 = second(om, fine, mid, base, L)
        sizes = {lad: json.load(open(vl.OUT))[f"{om} {lad}"]["sizes"].get(L) for lad in (base, mid, fine)}
        print(f"W3c run 84: P_ver's {L} part at omega {om}: the first density step {base} -> {mid} at the ladder's bottom "
              f"and the second, {mid} -> {fine} ({L} sizes {sizes}); Y_L = k [p_L - c_L] with each ladder's own c_L "
              "(NOTES.md section 100). Estimates.")
        for k, a, b, q in tab:
            print(f"  k {mp.nstr(k, 6):>7}: {mid} - {base} {mp.nstr(a, 4):>11}, {fine} - {mid} {mp.nstr(b, 4):>11}, "
                  f"ratio {mp.nstr(q, 4) if q is not None else '-'}")
        print(f"  over [0, 1e4] (trapezoid on the nodes): {mid} - {base} {mp.nstr(i1, 4)}, {fine} - {mid} {mp.nstr(i2, 4)}, "
              f"ratio {mp.nstr(i2 / i1, 4)}")
        return
    if argv and argv[0] == "top":
        om = int(argv[1]) if len(argv) > 1 else 4
        L = argv[2] if len(argv) > 2 else "Pe"
        tab, i_s, i_d = top(om, L)
        allr = json.load(open(vl.OUT))
        sizes = {lad: allr[f"{om} {lad}"]["sizes"].get(L) for lad in ("r2x", "r2xx", "r2xa", "r2xxa")}
        print(f"W3c run 85: P_ver's {L} part at omega {om}: the top step 40 960 -> 655 360 on the sparse bottom (r2x -> "
              f"r2xx) and on the dense bottom (r2xa -> r2xxa) ({L} sizes {sizes}); Y_L = k [p_L - c_L] with each "
              "ladder's own c_L (NOTES.md section 101). Estimates.")
        for k, a, b, q in tab:
            print(f"  k {mp.nstr(k, 6):>7}: r2xx - r2x {mp.nstr(a, 4):>11}, r2xxa - r2xa {mp.nstr(b, 4):>11}, ratio "
                  f"{mp.nstr(q, 4) if q is not None else '-'}")
        print(f"  over [0, 1e4] (trapezoid on the nodes): r2xx - r2x {mp.nstr(i_s, 4)}, r2xxa - r2xa {mp.nstr(i_d, 4)}")
        return
    if argv and argv[0] == "rows":
        om = int(argv[1]) if len(argv) > 1 else 4
        lad = argv[2] if len(argv) > 2 else "halfx"
        wk = int(argv[3]) if len(argv) > 3 else 3
        others = tuple(argv[4].split(",")) if len(argv) > 4 else None
        print(f"W3c run 82: P_ver's ³Pᵉ part of 2³P alone on the dense k grid, Phi(omega {om}), channel ladder {lad}"
              + (f", partner exponents {others}" if others else "") + " (he_2p_verk's matrices; NOTES.md section 98). "
              "Estimates on finite bases.", flush=True)
        r = rows_pe(om, lad, wk, others=others)
        vl.store(r)
        print({k: v for k, v in r.items() if k != "rows"}, flush=True)
    elif argv and argv[0] == "drows":
        # run 83: the ³Dᵉ part alone on a ladder (rows_one with L = "De"), merged into a stored record "OMEGA LADDER" if
        # there is one (sizes, c_L, a_L and rows get a "De" entry), else stored as a new record
        om = int(argv[1]) if len(argv) > 1 else 4
        lad = argv[2] if len(argv) > 2 else "halfx"
        wk = int(argv[3]) if len(argv) > 3 else 3
        others = tuple(argv[4].split(",")) if len(argv) > 4 else None
        print(f"W3c run 83: P_ver's ³Dᵉ part of 2³P alone on the dense k grid, Phi(omega {om}), channel ladder {lad}"
              + (f", partner exponents {others}" if others else "") + " (he_2p_verk's matrices; NOTES.md section 99). "
              "Estimates on finite bases.", flush=True)
        dr = rows_one(om, lad, wk, "De", others=others)
        print({k: v for k, v in dr.items() if k != "rows"}, flush=True)
        store_merged(dr, "De")
    elif argv and argv[0] == "srows":
        # the ³S part on the same ladder (run 81's code, he_2p_ver_lnk.rows with channels=("S",)), merged into the
        # stored ³Pᵉ record "OMEGA LADDER" (sizes, c_L, a_L and rows get an "S" entry; the pole data are added)
        om = int(argv[1]) if len(argv) > 1 else 4
        lad = argv[2] if len(argv) > 2 else "halfx"
        wk = int(argv[3]) if len(argv) > 3 else 3
        approx = len(argv) > 4 and argv[4] == "approx"      # run 85: s refined by approximate solves (r2xq)
        install()
        print(f"W3c run 82: P_ver's ³S part of 2³P on the dense k grid, Phi(omega {om}), channel ladder {lad} "
              "(he_2p_ver_lnk.rows with channels=('S',); NOTES.md section 98). Estimates on finite bases."
              + (" Run 85: s refined by approximate solves (he_2p_pk_approx.refine; section 101)." if approx else ""),
              flush=True)
        s = vl.rows(om, lad, wk, channels=("S",), approx_s=approx)
        allr = json.load(open(vl.OUT))
        r = allr[f"{om} {lad}"]
        for key in ("sizes", "c_L", "a_L"):
            r[key]["S"] = s[key]["S"]
        for e, es in zip(r["rows"], s["rows"]):
            assert e["k"] == es["k"]
            e["S"], e["S smooth"] = es["S"], es["S smooth"]
        for key in ("k0", "alpha W_S/N", "beta W_S/N"):
            r[key] = s[key]
        r["seconds S"] = s["seconds"]
        if approx:
            r["S approx"] = True
        vl.store(r)
        print({k: v for k, v in s.items() if k != "rows"}, flush=True)
    elif argv and argv[0] == "band":
        om = int(argv[1]) if len(argv) > 1 else 4
        part = argv[2] if len(argv) > 2 else "r2xlo"
        full = argv[3] if len(argv) > 3 else "halfx"
        base = argv[4] if len(argv) > 4 else "r2x"
        L = argv[5] if len(argv) > 5 else "Pe"
        tab, ia, i_f = band(om, part, full, base, L)
        sizes = {lad: json.load(open(vl.OUT))[f"{om} {lad}"]["sizes"].get(L) for lad in (base, part, full)}
        print(f"W3c run 83: the density step {base} -> {full} of P_ver's {L} part at omega {om}, and the share of it that "
              f"{part} takes ({L} sizes {sizes}); Y_L = k [p_L - c_L] with each ladder's own c_L (NOTES.md section 99). "
              "Estimates.")
        for k, a, f, q in tab:
            print(f"  k {mp.nstr(k, 6):>7}: {part} - {base} {mp.nstr(a, 4):>11}, {full} - {base} {mp.nstr(f, 4):>11}, "
                  f"ratio {mp.nstr(q, 4) if q is not None else '-'}")
        print(f"  over [0, 1e4] (trapezoid on the nodes): {part} - {base} {mp.nstr(ia, 4)}, {full} - {base} "
              f"{mp.nstr(i_f, 4)}, ratio {mp.nstr(ia / i_f, 4)}")
    elif argv and argv[0] == "compare":
        om = int(argv[1]) if len(argv) > 1 else 4
        lad = argv[2] if len(argv) > 2 else "halfx"
        base = argv[3] if len(argv) > 3 else "r2x"
        ra, rb, tab = compare(om, lad, base)
        print(f"W3c run 82: Y_Pe/share = 3 k [p_Pe - c_Pe] on {lad} ({ra['sizes']}) and {base} ({rb['sizes']}) at omega "
              f"{om}, and the ³S part's Y_S/share = 9 k [p_S - c_S] on {base} (NOTES.md section 98). Estimates.")
        print(f"  c_Pe: {lad} {ra['c_L']['Pe']}, {base} {rb['c_L']['Pe']}; a_Pe: {lad} {ra['a_L']['Pe']}, "
              f"{base} {rb['a_L']['Pe']}")
        for k, a, b, dab, dbs, das in tab:
            print(f"  k {k:>7}: Pe/share {lad} {mp.nstr(a, 10)}, {base} {mp.nstr(b, 10)}, difference {mp.nstr(dab, 4)}; "
                  f"Pe - S per share: {base} {mp.nstr(dbs, 4)}, {lad} {mp.nstr(das, 4)}")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
