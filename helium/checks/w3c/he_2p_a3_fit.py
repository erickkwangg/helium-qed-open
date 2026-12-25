"""W3c (blind checker), run 62: Φ's own A3 and D3 of P_L3 for 2³P fitted to the subtracted rows, with appendix C's B3
and C3 on Φ (the 2³P analog of he_pl3_tail.py, NOTES.md section 28; here section 75). Pointwise rows only: no integral
over k, no value of E_L3. Every number is an estimate.

Appendix C (YPP18 v3, source lines 1078 to 1089; section 28): B3 = 2 sqrt(2) Z^2 <4 pi [delta(r1) + delta(r2)]> and
C3 = -2 Z^3 <4 pi [delta(r1) + delta(r2)]>; appendix B (lines 815 to 829; he_2p_b2.py): B_2 = -sqrt(2) Z^2 <4 pi [...]>.
So B3 = -2 B_2 and C3 = sqrt(2) Z B_2 exactly, and the same scalar expectation value serves a P state (he_2p_b2.py's
docstring). he_2p_own_d_shared.json holds B_2 and the s-wave cusp ratio rho of the shared 2³P states (run 44), and, as for
2³S (section 28) and for P_L2 of 2³P (run 40's law, section 53), Φ's own constants are taken as B3 (1 + rho), C3 (1 + rho).

The rows k R_N(k)/10 = -k Q_N(k) by he_2p_sub_rows' fast route (SubRows(fast_build=True), SubRows.fast, deflated in ³Pᵒ
and ³S; section 74) at the integer k of he_pl3_tail.WINDOWS (256 to 2^20 in steps of about sqrt 2) follow Φ's large-k form

    k R(k)/10 = A3 + B3/sqrt(k) + C3 ln k / k + D3/k + (E ln k + F)/k^(3/2) + ...

up to where the ladder's reach ends (section 74 item 6). With B3 and C3 fixed, A3, D3, E and F are solved on four
neighbouring nodes, window by window (he_pl3_tail.fit), with Φ's own B3, C3 and with the printed ones (rho = 0); and with
B3 free (five nodes, C3 fixed; he_pl3_tail.fit_b), a direct test of appendix C's B3 on 2³P. A window whose A3 agrees with
its neighbours is where the rows follow the form; the fitted A3 is set against the basis's own A3_N, which lies above
Φ's A3 by the ladder's reach (section 74 item 6: the steps of A3_N fall by about 0.39 per rung).

Run:  python helium/checks/w3c/he_2p_a3_fit.py OMEGA KAPPA ...   (rows, then the fits; output he_2p_a3_fit_output.txt)
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl3_tail as tail  # noqa: E402

Z = 2
KS = sorted({k for w in tail.WINDOWS for k in w})
CONSTANTS = os.path.join(HERE, "he_2p_own_d_shared.json")


def constants(omega):
    """(B3, C3) printed and (B3, C3) times 1 + rho, from B_2 and rho of he_2p_own_d_shared.json at omega."""
    d = json.load(open(CONSTANTS, encoding="utf-8"))[str(omega)]
    B2, rho = mp.mpf(d["B2"]), mp.mpf(d["rho"])
    B3, C3 = -2 * B2, mp.sqrt(2) * Z * B2
    return dict(B2=B2, rho=rho, B3=B3, C3=C3, B3own=B3 * (1 + rho), C3own=C3 * (1 + rho))


def rows(omega, steep, ks=KS):
    """{k: k R_N(k)/10} (mpf, 40 digits) by the fast route, and A3_N; printed as they come."""
    import flint
    import he_2p_sub_rows as R
    t0 = time.time()
    sr = R.SubRows(omega, steep, 384, R.ODD + R.EVEN, None, fast_build=True, fprec=384)
    with sr._ctx():
        A3N = sum((d["A3"] for d in sr.data.values()), flint.arb(0))
    print(f"  bases {', '.join(f'{L} {d['n']}' for L, d in sr.data.items())}; A3_N = {A3N.str(12)}; built in "
          f"{time.time() - t0:.1f} s", flush=True)
    out = {}
    with sr._ctx():
        for k in ks:
            t = time.time()
            kk = flint.arb(k)
            q = sum((sr.fast(L, kk)[0] for L in sr.data), flint.arb(0))
            val = (-kk * q).mid()
            out[k] = mp.mpf(val.str(40, radius=False))
            print(f"  k = {k}: k R_N/10 = {mp.nstr(out[k], 16)} ({time.time() - t:.1f} s)", flush=True)
    return out, mp.mpf(A3N.mid().str(40, radius=False))


def fits(rw, c, A3N):
    print(f"  B_2 {mp.nstr(c['B2'], 12)}, rho {mp.nstr(c['rho'], 6)}: printed B3 {mp.nstr(c['B3'], 10)}, C3 "
          f"{mp.nstr(c['C3'], 10)}; times 1 + rho {mp.nstr(c['B3own'], 10)}, {mp.nstr(c['C3own'], 10)}")
    print("  window                          A3 (B3, C3 of Phi)   D3          A3 (printed B3, C3)  D3          A3 - A3_N")
    out = dict(win=[], winb=[])
    for w in [w for w in tail.WINDOWS if all(k in rw for k in w)]:
        x1 = tail.fit(rw, w, c["B3own"], c["C3own"])
        x0 = tail.fit(rw, w, c["B3"], c["C3"])
        out["win"].append((w, x1, x0))
        print(f"  {str(w):30s}  {mp.nstr(x1[0], 10):>18s}  {mp.nstr(x1[1], 8):>10s}  {mp.nstr(x0[0], 10):>18s}  "
              f"{mp.nstr(x0[1], 8):>10s}  {mp.nstr(x1[0] - A3N, 4):>10s}")
    print("  B3 free (C3 of Phi fixed; A3, B3, D3, E, F on five nodes):")
    for w in [w for w in tail.WINDOWS_B if all(k in rw for k in w)]:
        x = tail.fit_b(rw, w, c["C3own"])
        out["winb"].append((w, x))
        print(f"  {str(w):36s}  A3 {mp.nstr(x[0], 10):>14s}  B3 {mp.nstr(x[1], 10):>13s} (B3 of Phi "
              f"{mp.nstr(c['B3own'], 10)}: ratio - 1 {mp.nstr(x[1] / c['B3own'] - 1, 3)})  D3 {mp.nstr(x[2], 8)}")
    return out


def main(argv):
    omega, steep = int(argv[0]), tuple(argv[1:])
    mp.mp.dps = 40
    print(f"== python he_2p_a3_fit.py {' '.join(argv)}", flush=True)
    c = constants(omega)
    rw, A3N = rows(omega, steep)
    mp.mp.dps = 40
    fits(rw, c, A3N)


if __name__ == "__main__":
    main(sys.argv[1:])
