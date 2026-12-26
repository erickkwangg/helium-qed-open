"""W3c (blind checker), run 78: P_pwf's delta psi part of helium 2³P with steep functions on the p electron in delta
psi's basis (he_2p_t2.psteep_set, run 77), at k >= 0 on run 70's channel ladders, and A1's delta psi part on Phi directly
(NOTES.md section 93). Blind to the lead (section 0). Every helium number here is an estimate on finite bases; the checks
compare two routes to one exact quantity. No integral over k, no value of E_L1, no QED number.

Run 77 found that delta psi_A goes as (Z/4)(x_a/r_a) times Phi's amplitude at the p electron's nucleus, which run 69's
response set (steep exponents on the s electron only) cannot follow; p-steep functions x1 r1^a r2^b r^c
e^(-kappa r1 - beta r2) lowered T2 of appendix A's printed D1 by about 0.01 but moved P_pwf's delta psi part at k = 0 by
only 4.5e-6 (`he_2p_t2.td0_check`). Here the same functions enter P_pwf's delta psi rows (run 70's he_2p_pwf.rows):

    T_d(k) = 2 sum_L W_L d_L^T [(E - k) S_L - H_L]^-1 b_L / N,   d_L = B_L c,

with the ³S channel's 2³S pole deflated as there, for delta psi on run 69's set (Phi's shared basis plus the r4 ladder,
steep degree 3, c <= 1) and on that set plus psteep_set(r4, 3), in forms (B) and (A), on one channel basis. Also A1's
delta psi part on Phi directly, 2 <dpsi|lap_P Phi>/N (he_2p_pwf.a1_direct), the limit of k T_d for a complete channel
basis, and the basis's own limit -2 sum_L W_L d_L^T S_L^-1 b_L / N.

Checks:
  (L) the p-steep columns of B_L by an exact identity: on chan_for(omega) without steep pairs, whose spans hold
      R Phi's length functions, sum_L W_L (B_L e_j)^T S_L^-1 l_L = sum_ij <grad^i F_j^j|R^i Phi^j>/pi^2
      = -6 <F_j|Phi>/pi^2 - <F_j|R . grad Phi>/pi^2 (by parts, div R = 6) for every delta psi basis function F_j
      (he_2p_dpsi.rgrad and he_pl1_ver.vec_dot on the right: another code path), as run 70's (Q2) for Q; on Phi itself
      it is run 36's (I2), -3 N, and on delta psi (orthogonal to Phi) it is run 69's length form;
  (a) the deflated rows plus their pole equal plain solves at k = 1 (run 70's check (a)), for the new delta psi too;
  (R) on run 69's set the rows equal run 70's stored rows (he_2p_pwf_rows/<ladder>_w<omega>.json) at every printed digit.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_ps.py check [OMEGA]          (check (L); small bases)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_ps.py rows OMEGA [LADDER [WORKERS [dense [prungs=I,J,...]]]]
          (rows stored in he_2p_pwf_ps_rows/<ladder>_w<omega>[_dense][_pIJ...].json; dense: the k nodes KS_DENSE;
          prungs: only these rungs of the p-steep ladder; output he_2p_pwf_ps_output.txt)
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_dpsi as dp  # noqa: E402  (sets the paths to R3c's code and helium/wavefunctions)
import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_t2 as t2  # noqa: E402

hv, ea = dp.hv, dp.ea
SETS = pw.SETS
KS = ("0", "0.01", "0.1", "1", "10", "100", "300", "1000", "3000", "10000", "30000", "100000")
KS_DENSE = ("0", "1", "10", "100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000", "20000", "30000", "50000",
            "100000")
ROWS_DIR = os.path.join(HERE, "he_2p_pwf_ps_rows")
DLADDER, DDEG, DMAX_C = "r4", 3, 1           # run 69's response set, as in run 70's rows
PLADDER, PDEG = "r4", 3                       # run 77's p-steep set


def response_sets(omega, pladder=PLADDER, pdeg=PDEG, prungs=None):
    """Run 69's set and the p-steep functions (all rungs, or the rung indices in prungs)."""
    fb0 = dp.phi_basis(omega) + dp.steep_set(DLADDER, DDEG, max_c=DMAX_C)
    extra = t2.psteep_set(pladder, pdeg)
    if prungs is not None:
        per = len(extra) // len(dp.LADDERS[pladder])
        extra = [f for r in prungs for f in extra[r * per:(r + 1) * per]]
    return fb0, extra


def check_length(omega=2, prungs=(0, 6), n_old=6, prec=384):
    """(L): sum_L W_L (B_L e_j)^T S_L^-1 l_L against -6 <F_j|Phi>/pi^2 - <F_j|R . grad Phi>/pi^2 on the p-steep
    functions of the rungs prungs (kappa 8 and 32768 by default) and n_old functions of run 69's set (its last ones, on
    its steepest rung)."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    st = dp.State(omega)
    fb0, extra = response_sets(omega, prungs=prungs)
    fs = fb0[-n_old:] + extra
    chan = C.chan_for(omega, SETS, 0)
    xc = flint.fmpq_mat([[v] for v in st.xq])
    Y = dp.rgrad(st.vec)
    X = (st.vec.V[1], st.vec.V[2])
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        lhs = [flint.arb(0) for _ in fs]
        for L, basis in chan.items():
            S = flint.arb_mat(C.channel_matrices(L, basis)[1])
            l_ = flint.arb_mat(C.source_matrix(L, basis, st.basis, "len") * xc)
            y = S.solve(l_)
            Bv = flint.arb_mat(C.source_matrix(L, basis, fs, "vel"))
            w = flint.arb(C.WEIGHTS[L])
            for j in range(len(fs)):
                lhs[j] += w * sum((Bv[i, j] * y[i, 0] for i in range(len(basis))), flint.arb(0))
    finally:
        flint.ctx.prec = old
    out = []
    for j, f in enumerate(fs):
        one = [0] * len(fs)
        one[j] = 1
        Fj = dp.vec_of(fs, one)
        rhs = -6 * hv.vec_dot(Fj, X) - hv.vec_dot(Fj, Y)
        lv = mp.mpf(lhs[j].mid().str(45, radius=False))
        out.append(dict(prim=(f.a, f.b, f.c, str(f.alpha), str(f.beta)), lhs=lv, rhs=rhs,
                        rel=abs(lv - rhs) / max(abs(rhs), mp.mpf(10) ** -40), psteep=j >= n_old))
    return dict(omega=omega, channels={L: len(b) for L, b in chan.items()}, items=out, seconds=time.time() - t0)


def _arbcol(vals):
    return flint.arb_mat([[v] for v in vals])


def rows(omega, ladder="r4", workers=2, ks=KS, pladder=PLADDER, pdeg=PDEG, check_k="1", prungs=None):
    """T_d(k) at the nodes ks for delta psi on run 69's set ("0") and with psteep_set added ("p"), forms (B) and (A),
    on chan_for(omega, steep = he_2p_pwf.LADDERS[ladder]) with the ³S channel's 2³S pole deflated; A1's delta psi parts
    on Phi directly; the basis limits; check (a) at check_k."""
    import he_2p_pk as pk
    mp.mp.dps = ea.DPS
    t0 = time.time()
    dp.hb.install()
    st = dp.State(omega)
    fb0, extra = response_sets(omega, pladder, pdeg, prungs)
    fb = fb0 + extra
    n0, n = len(fb0), len(fb)
    raw = dp.raw_source(fb, st, workers)
    sh = dp.a_shift(fb, st, workers)
    sol = {}
    for tag, m in (("0", n0), ("p", n)):
        sol["B" + tag] = dp.solve(fb[:m], st, raw[:m])
        sol["A" + tag] = dp.solve(fb[:m], st, raw[:m], [v[1] for v in sh[:m]])
    coef = {k: list(r["c"]) + [flint.arb(0)] * (n - r["n"]) for k, r in sol.items()}
    t1 = time.time()
    a1 = pw.a1_direct(st, fb, coef)
    t2_ = time.time()
    steep = pw.LADDERS[ladder]
    ch = pk.Channels(omega, prec=pw.PREC, steep=steep)
    chan = C.chan_for(omega, SETS, 0, steep=steep)
    t3 = time.time()
    keys = list(coef)
    out = {"omega": omega, "ladder": ladder, "dpsi": f"{DLADDER}, deg {DDEG}, max_c {DMAX_C}",
           "psteep": f"{pladder}, deg {pdeg} ({len(extra)} functions)", "N_dpsi": {"0": n0, "p": n},
           "channels": {L: len(b) for L, b in chan.items()},
           "E2": {k: dp.fmt(r["E2"], 16) for k, r in sol.items()},
           "A1 direct": {k: mp.nstr(v, 16) for k, v in a1.items()}}
    with ch._ctx():
        N = ch.N
        src = {}
        for L, basis in chan.items():
            Bv = flint.arb_mat(C.source_matrix(L, basis, fb, "vel"))
            src[L] = {k: Bv * _arbcol(c) for k, c in coef.items()}
        t4 = time.time()
        d = ch.data["S"]
        WS = flint.arb(C.WEIGHTS["S"])
        s_dot = {k: (d["s"].transpose() * src["S"][k])[0, 0] for k in keys}
        perp = {k: src["S"][k] - d["Ss"] * s_dot[k] for k in keys}
        resid = {k: 2 * WS * s_dot[k] * d["c"] / N for k in keys}
        out["k0"] = ch.k0.mid().str(20, radius=False)
        out["residue"] = {k: v.mid().str(16, radius=False) for k, v in resid.items()}
        lim = {k: flint.arb(0) for k in keys}
        for L in chan:
            e = ch.data[L]
            y = e["S"].solve(e["b"], algorithm="approx")
            for k in keys:
                lim[k] += -2 * flint.arb(C.WEIGHTS[L]) * (src[L][k].transpose() * y)[0, 0] / N
        out["limit"] = {k: v.mid().str(16, radius=False) for k, v in lim.items()}
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            M = d["H"] - (ch.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
            y = M.solve(d["bperp"], algorithm="approx")
            row = {k_: resid[k_] / (ch.k0 - k) - 2 * WS * (perp[k_].transpose() * y)[0, 0] / N for k_ in keys}
            for L in ("Pe", "De"):
                e = ch.data[L]
                y = (e["H"] - (ch.E - k) * e["S"]).solve(e["b"], algorithm="approx")
                for k_ in keys:
                    row[k_] += -2 * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
            entry = {"k": kstr, **{k_: v.mid().str(20, radius=False) for k_, v in row.items()}}
            if kstr == check_k:
                plain = {k_: flint.arb(0) for k_ in keys}
                for L in chan:
                    e = ch.data[L]
                    y = (e["H"] - (ch.E - k) * e["S"]).solve(e["b"])
                    for k_ in keys:
                        plain[k_] += -2 * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
                entry["(a)"] = {k_: (row[k_] - plain[k_]).mid().str(3, radius=False) for k_ in keys}
            table.append(entry)
            kk = mp.mpf(kstr)
            dB = mp.mpf(entry["Bp"]) - mp.mpf(entry["B0"])
            dA = mp.mpf(entry["Ap"]) - mp.mpf(entry["A0"])
            print(f"  k {kstr:>7}: T_d (B) {mp.nstr(mp.mpf(entry['B0']), 14):>18} -> {mp.nstr(mp.mpf(entry['Bp']), 14):>18}"
                  f"   change: (B) {mp.nstr(dB, 6):>12} (A) {mp.nstr(dA, 6):>12};  k x change (B) {mp.nstr(kk * dB, 6):>12}"
                  f" (A) {mp.nstr(kk * dA, 6):>12}" + (f"   (a) {entry['(a)']}" if "(a)" in entry else ""), flush=True)
        out["rows"] = table
    out["seconds"] = dict(dpsi=round(t1 - t0), a1=round(t2_ - t1), channels=round(t3 - t2_), sources=round(t4 - t3),
                          rows=round(time.time() - t4))
    # (R): run 69's set against run 70's stored rows
    path70 = os.path.join(HERE, "he_2p_pwf_rows", f"{ladder}_w{omega}.json")
    if os.path.exists(path70):
        r70 = json.load(open(path70))
        by_k = {e["k"]: e for e in r70["rows"]}
        worst = mp.mpf(0)
        for e in table:
            if e["k"] in by_k:
                for f in ("B", "A"):
                    a, b = mp.mpf(e[f + "0"]), mp.mpf(by_k[e["k"]][f])
                    worst = max(worst, abs(a - b) / abs(b))
        out["(R) worst relative gap to run 70"] = mp.nstr(worst, 3)
    print(f"rows omega {omega}, channel ladder {ladder} {out['channels']}, delta psi N {out['N_dpsi']}: k0 {out['k0']}; "
          f"residues {out['residue']}; basis limits lim k T_d {out['limit']}; A1's parts on Phi directly "
          f"{out['A1 direct']}; E' {out['E2']}; (R) {out.get('(R) worst relative gap to run 70')}; seconds "
          f"{out['seconds']}", flush=True)
    return out


def main(argv):
    if argv and argv[0] == "check":
        r = check_length(int(argv[1]) if len(argv) > 1 else 2)
        print(f"(L) omega {r['omega']}, channels {r['channels']}: sum_L W_L (B_L e_j)^T S_L^-1 l_L against "
              f"-6<F_j|Phi>/pi^2 - <F_j|R.grad Phi>/pi^2 ({r['seconds']:.0f} s)")
        for it in r["items"]:
            print(f"   {'p-steep' if it['psteep'] else 'run 69 '} {it['prim']}: lhs {mp.nstr(it['lhs'], 20)}, "
                  f"relative gap {mp.nstr(it['rel'], 3)}")
    elif argv and argv[0] == "rows":
        omega = int(argv[1])
        ladder = argv[2] if len(argv) > 2 else "r4"
        workers = int(argv[3]) if len(argv) > 3 else 2
        dense = len(argv) > 4 and argv[4] == "dense"
        prungs = None                       # prungs=0,1,2,3: only these rungs of the p-steep ladder
        if len(argv) > 5 and argv[5].startswith("prungs="):
            prungs = tuple(int(x) for x in argv[5][len("prungs="):].split(","))
        print(f"W3c run 78: P_pwf's delta psi part T_d(k) of 2³P with run 69's response set (0) and with "
              f"psteep_set({PLADDER}, {PDEG}) added (p), forms (B) and (A), on channel ladder {ladder} at omega {omega} "
              "(NOTES.md section 93). Estimates on finite bases.", flush=True)
        r = rows(omega, ladder, workers, ks=KS_DENSE if dense else KS, prungs=prungs)
        tag = "" if prungs is None else "_p" + "".join(str(x) for x in prungs)
        if prungs is not None:
            r["prungs"] = list(prungs)
        os.makedirs(ROWS_DIR, exist_ok=True)
        with open(os.path.join(ROWS_DIR, f"{ladder}_w{omega}{'_dense' if dense else ''}{tag}.json"), "w") as fh:
            json.dump(r, fh, indent=1)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
