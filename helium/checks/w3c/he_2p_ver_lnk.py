"""P_ver's large-k terms for 2³P in its ³S and ³Pᵉ channels on a dense steep channel ladder (W3c run 81; NOTES.md
section 97). Blind to the lead (section 0). Every value on a finite basis is an estimate; nothing is compared with the
lead's or a published value. No integral over k, no value of E_L1, no QED number.

Why: the whole P_L1 carries C1 ln k / k^2 (appendix A), and for one electron (run 3's exact rows, `hyd_pl1_lnk.py`) and
for 2³S (run 29, section 40) the three parts carry (delta psi, Q, P_ver) = (2, -1, 0) C1; for 2³P run 81's refit
(`he_2p_lnk_refit.py`) reads the delta psi and Q parts at about 2 and -0.98 C1 on r2x. P_ver's share is the open one.
Its ³Dᵉ channel on r2x (1 054 functions) costs about an hour here (section 87's cost bullet), so this probes ³S and ³Pᵉ
only, which on r4 carry 1/9 and 3/9 of P_ver's large-k part (section 88's (2L + 1)/9 shares).

Per channel L, with he_2p_verk's matrices (channel_data with channels=("S", "Pe")): the part p_L(k) = W_L F_L(k)/N
(in ³S the full row, smooth part plus the 2³S double pole, he_2p_verk.SPole), its basis constant c_L = W_L b^T S^-1 b/(2N)
(half the channel's share of <P^2>_N, so that sum_L c_L - <P^2>/2 is he_2p_verk's c_N), and the basis's 1/k constant
a_L = 2 W_L (q^T S^-1 b - b^T S^-1 QB S^-1 b)/N. Then Y_L(k) = k [p_L(k) - c_L] tends to a_L on the basis, and its
physical part is that of k P_ver's share: -B1 share/sqrt k + (c ln k + d)/k + ... (section 40: P_ver has no A1 part and
-B1 in all). W_L(k) = k Y_L(k) is fitted like the refit's W (he_2p_lnk_refit.fit).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_lnk.py rows [OMEGA [LADDER [WORKERS]]]   (default 4 r2x 3)
      python helium/checks/w3c/he_2p_ver_lnk.py fit [OMEGA [LADDER]]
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

OUT = os.path.join(HERE, "he_2p_ver_lnk_rows.json")
KS = ("0", "1", "10", "100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000", "20000", "30000", "50000",
      "100000")       # he_2p_pwf_ps.KS_DENSE


def rows(omega=4, ladder="r2x", workers=3, channels=("S", "Pe"), ks=KS, prec=vk.PREC, approx_s=False, extra=0):
    """extra (run 88, NOTES.md section 104): he_2p_verk.channel_data's extra (that many more powers on Phi's own
    exponent sets in every channel); the record then carries "extra" and is stored under "OMEGA LADDER extraN"."""
    t0 = time.time()
    data = vk.channel_data(omega, ladder, workers, prec=prec, channels=channels, approx_s=approx_s, extra=extra)
    E, N, p2, hb_av, k0 = data["E"], data["N"], data["<P^2>"], data["<H_B>"], data["k0"]
    out = {"omega": omega, "ladder": ladder, "sizes": {L: d["n"] for L, d in data["ch"].items()},
           "E": mp.nstr(E, 20), "<H_B>": mp.nstr(hb_av, 16), "<P^2>": mp.nstr(p2, 16), "seconds build": data["seconds"]}
    if extra:
        out["extra"] = extra
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ea, hb, Na = vk._a(E), vk._a(hb_av), vk._a(N)
        W = {L: flint.arb(vk.C.WEIGHTS[L]) for L in data["ch"]}
        dS = data["ch"]["S"]
        sp = vk.SPole(dS, Ea, k0, hb)
        out["k0"] = k0.mid().str(20, radius=False)
        out["alpha W_S/N"] = (W["S"] * sp.alpha / Na).mid().str(16, radius=False)
        out["beta W_S/N"] = (W["S"] * sp.beta / Na).mid().str(16, radius=False)
        cl, al = {}, {}
        for L, d in data["ch"].items():
            z = d["S"].solve(d["b"], algorithm="approx")
            cl[L] = W[L] * (d["b"].transpose() * z)[0, 0] / (2 * Na)
            al[L] = 2 * W[L] * ((d["q"].transpose() * z)[0, 0] - (z.transpose() * d["QBE"] * z)[0, 0]) / Na
        out["c_L"] = {L: v.mid().str(20, radius=False) for L, v in cl.items()}
        out["a_L"] = {L: v.mid().str(20, radius=False) for L, v in al.items()}
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            t = k - k0
            e = {"k": kstr}
            sm = W["S"] * sp.smooth(k) / Na
            e["S smooth"] = sm.mid().str(25, radius=False)
            e["S"] = (sm + W["S"] * (sp.beta / (t * t) + sp.alpha / t) / Na).mid().str(25, radius=False)
            for L in data["ch"]:
                if L != "S":
                    e[L] = (W[L] * vk.plain_F(data["ch"][L], Ea, k, hb) / Na).mid().str(25, radius=False)
            table.append(e)
            print(f"  k {kstr:>7}: " + ", ".join(f"{L} {mp.nstr(mp.mpf(v), 14)}" for L, v in e.items() if L != "k"),
                  flush=True)
        out["rows"] = table
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    return out


def key(r):
    """A record's key in OUT: "OMEGA LADDER", and " extraN" after it for a record built with extra (run 88)."""
    return f"{r['omega']} {r['ladder']}" + (f" extra{r['extra']}" if r.get("extra") else "")


def update(fn):
    """Run 88: load OUT, let fn change the dict of records in place, and write it back atomically, all under an
    exclusive lock (a file in the system's temporary folder), so that P_ver jobs may store side by side (run 85's notes:
    store had no lock). Returns fn's value."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "w3c_" + os.path.basename(OUT) + ".lock"), "a") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        try:
            allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
            res = fn(allr)
            tmp = OUT + ".tmp"
            with open(tmp, "w") as fh:
                json.dump(allr, fh, indent=1)
            os.replace(tmp, OUT)
        finally:
            fcntl.flock(lk, fcntl.LOCK_UN)
    return res


def store(r):
    update(lambda allr: allr.__setitem__(key(r), r))


def w_points(r, L, kmin=100):
    """W_L(k) = k Y_L(k) = k^2 [p_L(k) - c_L] at k >= kmin, and the channel's a_L."""
    mp.mp.dps = 30
    cL = mp.mpf(r["c_L"][L])
    pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) ** 2 * (mp.mpf(e[L]) - cL)) for e in r["rows"] if mp.mpf(e["k"]) >= kmin]
    return pts, mp.mpf(r["a_L"][L])


SHARE = {"S": mp.mpf(1) / 9, "Pe": mp.mpf(3) / 9, "De": mp.mpf(5) / 9}


def fits(r, windows=None):
    import he_2p_lnk_refit as rf
    c1, b1 = rf.constants()
    windows = windows or rf.WINDOWS
    tail = ["1/sqrt k", "ln k/sqrt k"]
    out = {}
    for L in [x for x in ("S", "Pe", "De") if x in r["c_L"]]:      # "De" since run 83 (he_2p_ver_pe.py drows)
        pts, aL = w_points(r, L)
        bsh = -b1 * SHARE[L]
        forms = [("a, b, c, d, e, f free", ["k", "sqrt k", "ln k", "1"] + tail, {}),
                 ("+ 1/k", ["k", "sqrt k", "ln k", "1"] + tail + ["1/k"], {}),
                 ("b fixed at -B1 (2L + 1)/9", ["k", "ln k", "1"] + tail, {"sqrt k": bsh}),
                 ("b fixed, + 1/k", ["k", "ln k", "1"] + tail + ["1/k"], {"sqrt k": bsh}),
                 ("b fixed, c = 0", ["k", "1"] + tail, {"sqrt k": bsh, "ln k": 0}),
                 ("b fixed, c = 0, + 1/k", ["k", "1"] + tail + ["1/k"], {"sqrt k": bsh, "ln k": 0}),
                 ("+ k^2", ["k^2", "k", "sqrt k", "ln k", "1"] + tail, {}),
                 ("+ k^2, + 1/k", ["k^2", "k", "sqrt k", "ln k", "1"] + tail + ["1/k"], {}),
                 ("+ k^2, b fixed", ["k^2", "k", "ln k", "1"] + tail, {"sqrt k": bsh}),
                 ("+ k^2, b fixed, + 1/k", ["k^2", "k", "ln k", "1"] + tail + ["1/k"], {"sqrt k": bsh})]
        for label, names, fixed in forms:
            for lo, hi in windows:
                sel = [(k, w) for k, w in pts if lo <= k <= hi]
                if len(sel) <= len(names):
                    continue
                co, res = rf.fit(sel, names, fixed)
                out[(L, label, lo, hi)] = {"c/C1": co["ln k"] / c1, "c/(C1 share)": co["ln k"] / (c1 * SHARE[L]),
                                           "b/B1": co["sqrt k"] / b1, "a": co["k"], "a_L": aL, "res": res,
                                           "k^2": co.get("k^2", 0)}
    return out


def main(argv):
    if argv and argv[0] == "rows":
        om = int(argv[1]) if len(argv) > 1 else 4
        lad = argv[2] if len(argv) > 2 else "r2x"
        wk = int(argv[3]) if len(argv) > 3 else 3
        import he_2p_pwf_gap as pg      # its extra channel ladders (d4, r2d, r2xx) in he_2p_pwf.LADDERS
        pg.install()
        print(f"W3c run 81: P_ver's ³S and ³Pᵉ parts of 2³P on the dense k grid, Phi(omega {om}), channel ladder {lad} "
              "(he_2p_verk's matrices; NOTES.md section 97). Estimates on finite bases.", flush=True)
        r = rows(om, lad, wk)
        store(r)
        print({k: v for k, v in r.items() if k != "rows"}, flush=True)
    elif argv and argv[0] == "fit":
        om = int(argv[1]) if len(argv) > 1 else 4
        lad = argv[2] if len(argv) > 2 else "r2x"
        r = json.load(open(OUT))[f"{om} {lad}"]
        print(f"W3c run 81: P_ver's ³S and ³Pᵉ parts (omega {om}, {lad}; sizes {r['sizes']}), W_L = k^2 [p_L - c_L] fitted "
              "by he_2p_lnk_refit's forms; c in units of C1 and of C1 times the channel's (2L + 1)/9 share, b in units "
              "of B1 (NOTES.md section 97). Estimates.", flush=True)
        f = fits(r)
        for L in ("S", "Pe", "De"):
            labels = []
            for (LL, label, lo, hi) in f:
                if LL == L and label not in labels:
                    labels.append(label)
            for label in labels:
                cells = [f"({lo}, {hi}) c {mp.nstr(v['c/C1'], 4)} C1 = {mp.nstr(v['c/(C1 share)'], 4)} share, "
                         f"b {mp.nstr(v['b/B1'], 5)} B1, a {mp.nstr(v['a'], 4)} (a_L {mp.nstr(v['a_L'], 4)}), "
                         + (f"k^2 {mp.nstr(v['k^2'], 4)}, " if v["k^2"] else "") + f"res {mp.nstr(v['res'], 2)}"
                         for (LL, lab, lo, hi), v in f.items() if LL == L and lab == label]
                print(f"  {L}, {label}: " + "; ".join(cells), flush=True)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
