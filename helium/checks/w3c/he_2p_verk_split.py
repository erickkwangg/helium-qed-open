"""W3c (blind checker), run 74: run 73's stored P_ver rows of 2³P at large k split by channel (NOTES.md section 88, last
bullets; section 87's item 1). Blind to the lead (section 0). Estimates on finite bases; no integral over k, no value of
E_L1, no QED number.

On a finite basis each channel's part F_L W_L/N tends to c_L = (1/2) W_L b_L^T S_L^-1 b_L/N at large k (section 87's
c_N = sum_L c_L - <P^2>/2). So D_L(k) = k (F_L W_L/N - c_L), with the ³S pole parts added back to the ³S column
(beta W_S/N/(k - k0)^2 + alpha W_S/N/(k - k0), run 73's stored coefficients), splits k (P_ver,N - c_N) = sum_L D_L by
channel. c_L needs only the exact channel matrices and sources (he_2p_channels), not H_B. Checks: sum_L c_L - <P^2>/2
equals run 73's stored c_N, and sum_L D_L its stored k (P_ver,N - c_N).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verk_split.py OMEGA LADDER ...   (pairs; default 4 none 4 r4)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verk_split.py pk OMEGA LADDER ...   (the same for P(k), pk_split)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_verd as vd  # noqa: E402

ver, C, dp, hv, ea = vd.ver, vd.C, vd.dp, vd.hv, vd.ea
LARGE = ("100", "1000", "10000", "100000")


def c_parts(omega, ladder, prec=400):
    """c_L = (1/2) W_L b^T S^-1 b / N on chan_for(omega) (steep pairs of he_2p_pwf.LADDERS[ladder] unless 'none')."""
    import he_2p_pwf as pw
    mp.mp.dps = ea.DPS
    st = dp.State(omega)
    X = (st.vec.V[1], st.vec.V[2])
    N = hv.vec_dot(X, X)
    steep = pw.LADDERS[ladder] if ladder != "none" else ()
    chan = C.chan_for(omega, ver.SETS, 0, steep=steep)
    xq = flint.fmpq_mat([[x] for x in st.xq])
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Na = flint.arb(mp.nstr(N, ea.DPS))
        out = {}
        for L in ("S", "Pe", "De"):
            _, S = C.channel_matrices(L, chan[L])
            b = flint.arb_mat(C.source_matrix(L, chan[L], st.basis, "vel") * xq)
            out[L] = flint.arb(C.WEIGHTS[L]) * (b.transpose() * flint.arb_mat(S).solve(b))[0, 0] / (2 * Na)
        return {L: mp.mpf(v.mid().str(40, radius=False)) for L, v in out.items()}, {L: len(v) for L, v in chan.items()}
    finally:
        flint.ctx.prec = old


def split(omega, ladder):
    mp.mp.dps = 40
    with open(os.path.join(HERE, "he_2p_verk_rows", f"{ladder}_w{omega}.json")) as fh:
        d = json.load(fh)
    cl, sizes = c_parts(omega, ladder)
    assert sizes == d["sizes"], (sizes, d["sizes"])
    p2 = mp.mpf(d["<P^2>"])
    cN = mp.mpf(d["(d) limit c_N = (1/2) sum W b^T S^-1 b/N - <P^2>/2"])
    k0, bW, aW = mp.mpf(d["k0"]), mp.mpf(d["beta W_S/N"]), mp.mpf(d["alpha W_S/N"])
    print(f"omega {omega}, ladder {ladder} {sizes}: c_S, c_Pe, c_De = {', '.join(mp.nstr(cl[L], 10) for L in cl)};"
          f" sum - <P^2>/2 - stored c_N = {mp.nstr(sum(cl.values()) - p2 / 2 - cN, 3)}", flush=True)
    rows = {r["k"]: r for r in d["rows"]}
    out = {"omega": omega, "ladder": ladder, "sizes": sizes, "c_L": {L: mp.nstr(v, 20) for L, v in cl.items()},
           "sum c_L - <P^2>/2 - stored c_N": mp.nstr(sum(cl.values()) - p2 / 2 - cN, 3), "rows": []}
    for kstr in LARGE:
        r, k = rows[kstr], mp.mpf(kstr)
        t = k - k0
        F = {"S": mp.mpf(r["S smooth"]) + bW / t ** 2 + aW / t, "Pe": mp.mpf(r["Pe"]), "De": mp.mpf(r["De"])}
        D = {L: k * (F[L] - cl[L]) for L in F}
        tot = mp.mpf(r["k (P_ver,N - c_N)"])
        print(f"  k {kstr:>7}: D_S {mp.nstr(D['S'], 8):>14}  D_Pe {mp.nstr(D['Pe'], 8):>14}  D_De {mp.nstr(D['De'], 8):>14}"
              f"   sum - stored k(P_ver,N - c_N) {mp.nstr(sum(D.values()) - tot, 3)}", flush=True)
        out["rows"].append({"k": kstr, **{f"D_{L}": mp.nstr(v, 15) for L, v in D.items()},
                            "sum - stored": mp.nstr(sum(D.values()) - tot, 3)})
    return out


PK_KS = ("10", "100", "1000", "10000", "100000")


def pk_split(omega, ladder, ks=PK_KS):
    """The same split for P(k) of 2³P itself (section 49; he_2p_pk.Channels.plain, exact matrices): kP_L(k) tends to
    -l_L = -W_L b^T S^-1 b/N, and sqrt(k) (k P_L + l_L) to the channel's part of the s-wave-cusp term B/sqrt(k) where
    the basis follows P(k) (a reading to test: shares (2L + 1)/9 as for P_ver above), then falls off as the basis's
    1/k term takes over."""
    import he_2p_pk as pk
    import he_2p_pwf as pw
    mp.mp.dps = 40
    steep = pw.LADDERS[ladder] if ladder != "none" else ()
    ch = pk.Channels(omega, prec=384, steep=steep)
    sizes = {L: ch.data[L]["n"] for L in ("S", "Pe", "De")}
    with ch._ctx():
        lim = {L: flint.arb(C.WEIGHTS[L]) * (ch.data[L]["b"].transpose() * ch.data[L]["S"].solve(ch.data[L]["b"]))[0, 0]
               / ch.N for L in sizes}
    lim = {L: mp.mpf(v.mid().str(40, radius=False)) for L, v in lim.items()}
    print(f"P(k): omega {omega}, ladder {ladder} {sizes}: l_S, l_Pe, l_De = {', '.join(mp.nstr(v, 10) for v in lim.values())}",
          flush=True)
    w = {"S": mp.mpf(1) / 9, "Pe": mp.mpf(3) / 9, "De": mp.mpf(5) / 9}
    out = {"omega": omega, "ladder": ladder, "sizes": sizes, "l_L": {L: mp.nstr(v, 20) for L, v in lim.items()}, "rows": []}
    for kstr in ks:
        k = mp.mpf(kstr)
        D = {L: mp.sqrt(k) * (k * mp.mpf(ch.plain(L, flint.arb(kstr)).mid().str(40, radius=False)) + lim[L]) for L in sizes}
        tot = sum(D.values())
        dev = {L: D[L] / (w[L] * tot) - 1 for L in D}
        print(f"  k {kstr:>7}: sqrt(k)(k P_L + l_L): S {mp.nstr(D['S'], 8):>13}  Pe {mp.nstr(D['Pe'], 8):>13}"
              f"  De {mp.nstr(D['De'], 8):>13};  D_L/((2L+1) sum/9) - 1: "
              + "  ".join(f"{L} {mp.nstr(v, 3)}" for L, v in dev.items()), flush=True)
        out["rows"].append({"k": kstr, **{f"D_{L}": mp.nstr(v, 15) for L, v in D.items()},
                            **{f"share dev {L}": mp.nstr(v, 3) for L, v in dev.items()}})
    return out


if __name__ == "__main__":
    if sys.argv[1:2] == ["pk"]:
        args = sys.argv[2:] or ["4", "none", "4", "r4"]
        res = [pk_split(int(o), lad) for o, lad in zip(args[::2], args[1::2])]
        with open(os.path.join(HERE, "he_2p_verk_split_pk_rows.json"), "w") as fh:
            json.dump(res, fh, indent=1)
    else:
        args = sys.argv[1:] or ["4", "none", "4", "r4"]
        res = [split(int(o), lad) for o, lad in zip(args[::2], args[1::2])]
        with open(os.path.join(HERE, "he_2p_verk_split_rows.json"), "w") as fh:
            json.dump(res, fh, indent=1)
