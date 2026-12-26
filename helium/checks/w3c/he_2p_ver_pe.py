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

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_pe.py rows [OMEGA [LADDER [WORKERS]]]   (default 4 halfx 3)
      python helium/checks/w3c/he_2p_ver_pe.py compare [OMEGA [LADDER [BASE]]]                  (default 4 halfx r2x)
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
                     "1920", "2560", "3840", "5120", "7680", "10240", "15360", "20480", "30720", "40960")}


def install():
    import he_2p_pwf as pw
    import he_2p_pwf_gap as pg
    pg.install()
    for name, lad in LADDERS.items():
        pw.LADDERS.setdefault(name, lad)


def rows_pe(omega=4, ladder="halfx", workers=3, ks=vl.KS, prec=vk.PREC, others=None):
    """The ³Pᵉ part's rows p_Pe(k) at the nodes ks, with c_Pe and a_Pe, in he_2p_ver_lnk's row format."""
    install()
    t0 = time.time()
    data = vk.channel_data(omega, ladder, workers, prec=prec, channels=("Pe",), others=others)
    E, N, p2, hb_av = data["E"], data["N"], data["<P^2>"], data["<H_B>"]
    label = ladder if others is None else ladder + "+" + ",".join(others)
    out = {"omega": omega, "ladder": label, "sizes": {L: d["n"] for L, d in data["ch"].items()},
           "E": mp.nstr(E, 20), "<H_B>": mp.nstr(hb_av, 16), "<P^2>": mp.nstr(p2, 16), "seconds build": data["seconds"]}
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ea, hb, Na = vk._a(E), vk._a(hb_av), vk._a(N)
        d = data["ch"]["Pe"]
        W = flint.arb(vk.C.WEIGHTS["Pe"])
        z = d["S"].solve(d["b"], algorithm="approx")
        cl = W * (d["b"].transpose() * z)[0, 0] / (2 * Na)
        al = 2 * W * ((d["q"].transpose() * z)[0, 0] - (z.transpose() * d["QBE"] * z)[0, 0]) / Na
        out["c_L"] = {"Pe": cl.mid().str(20, radius=False)}
        out["a_L"] = {"Pe": al.mid().str(20, radius=False)}
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            v = W * vk.plain_F(d, Ea, k, hb) / Na
            table.append({"k": kstr, "Pe": v.mid().str(25, radius=False)})
            print(f"  k {kstr:>7}: Pe {mp.nstr(mp.mpf(table[-1]['Pe']), 14)}", flush=True)
        out["rows"] = table
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    return out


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


def main(argv):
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
    elif argv and argv[0] == "srows":
        # the ³S part on the same ladder (run 81's code, he_2p_ver_lnk.rows with channels=("S",)), merged into the
        # stored ³Pᵉ record "OMEGA LADDER" (sizes, c_L, a_L and rows get an "S" entry; the pole data are added)
        om = int(argv[1]) if len(argv) > 1 else 4
        lad = argv[2] if len(argv) > 2 else "halfx"
        wk = int(argv[3]) if len(argv) > 3 else 3
        install()
        print(f"W3c run 82: P_ver's ³S part of 2³P on the dense k grid, Phi(omega {om}), channel ladder {lad} "
              "(he_2p_ver_lnk.rows with channels=('S',); NOTES.md section 98). Estimates on finite bases.", flush=True)
        s = vl.rows(om, lad, wk, channels=("S",))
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
        vl.store(r)
        print({k: v for k, v in s.items() if k != "rows"}, flush=True)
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
