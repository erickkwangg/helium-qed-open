"""W3c (blind checker), run 74: the k = 0 guard of P_L1 for helium 2³P with all three parts by the channel solves
(NOTES.md section 89; section 87's item 3). Blind to the lead (section 0). Estimates on finite bases; no integral over
k, no value of E_L1, no QED number.

For an exact state P_L1(0) = P_pwf(0) + P_ver(0) = -(5/4) <p1^2 + p2^2> - 2 <1/r> (section 33; <p1^2 + p2^2> =
2 (E - <V>)), the guard g1 of rule HE-E1 for 2³S. Here, on chan_for(omega) without steep pairs (the bases of
section 83's and 84's k = 0 solves and of run 73's rows "none"), on the shared 2³P state at omega:
    T_d,N(0)   = 2 sum_L W_L b_L(dpsi)^T (E S_L - H_L)^-1 b_L / N   (he_2p_dpsi.pwf_k0, forms (B) and (A); delta psi on
                 the shared basis at omega plus the r4 steep set, deg 3, c <= 1),
    T_Q,N(0)   = the Q part by the same solves (he_2p_pwf.check_q2),
    P_ver,N(0) = run 73's stored k = 0 row (he_2p_verk_rows/none_w<omega>.json),
and g1 = T_d,N(0) + T_Q,N(0) + P_ver,N(0) - P_L1(0), with P_L1(0) on the same state (he_2p_dpsi.closed_k0's formula).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_l1_k0.py [OMEGA ...]   (default 2 3 4 5)
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_pwf as pw  # noqa: E402

dp, hv, ea = pw.dp, pw.hv, pw.ea
Q = flint.fmpq


def _m(v):
    return mp.mpf(v.mid().str(40, radius=False)) if isinstance(v, flint.arb) else mp.mpf(v)


def pl1_closed(omega):
    """P_L1(0) = -(5/4) 2 (E - <V>) - 2 <1/r> on the shared state (he_2p_dpsi.closed_k0's lines, without its solve)."""
    mp.mp.dps = ea.DPS
    st = dp.State(omega)
    X = (st.vec.V[1], st.vec.V[2])
    N = hv.vec_dot(X, X)
    r1 = hv.vec_dot(X, X, {(-1, 0, 0): Q(1)}) / N
    r12 = hv.vec_dot(X, X, {(0, 0, -1): Q(1)}) / N
    E = mp.mpf(dp.fmt(st.E, 40))
    vav = -dp.Z * 2 * r1 + r12
    return -mp.mpf(5) / 4 * 2 * (E - vav) - 2 * r12


def guard(omega, workers=3):
    t0 = time.time()
    pl1 = pl1_closed(omega)
    pw0 = dp.pwf_k0(omega, workers=workers)
    q2 = pw.check_q2(omega)
    path = os.path.join(HERE, "he_2p_verk_rows", f"none_w{omega}.json")
    if os.path.exists(path):
        with open(path) as fh:
            d = json.load(fh)
        ver = mp.mpf(next(r for r in d["rows"] if r["k"] == "0")["P_ver,N"])
    else:       # no stored row (omega 6): run 72's solve, printed to 14 digits
        import he_2p_verd as vd
        pv = vd.pver_n0(omega, workers=workers)
        d = {"sizes": {L: pv[L]["n"] for L in ("S", "Pe", "De")}}
        ver = mp.mpf(pv["P_ver,N(0), solve"])
    out = {"omega": omega, "P_L1(0)": pl1, "T_Q,N(0)": q2["solve"], "T_Q(0) closed": q2["closed"], "P_ver,N(0)": ver,
           "sizes": d["sizes"]}
    for k in ("B", "A"):
        td = _m(pw0[k]["solve"])
        out[f"T_d,N(0) {k}"] = td
        out[f"T_d(0) length {k}"] = _m(pw0[k]["length"])
        out[f"g1 {k}"] = td + q2["solve"] + ver - pl1
    out["seconds"] = round(time.time() - t0)
    print(f"guard omega {omega} {d['sizes']}: P_L1(0) {mp.nstr(pl1, 14)}; T_d,N(0) (B) {mp.nstr(out['T_d,N(0) B'], 12)},"
          f" (A) {mp.nstr(out['T_d,N(0) A'], 12)}; T_Q,N(0) {mp.nstr(q2['solve'], 12)}; P_ver,N(0) {mp.nstr(ver, 12)};"
          f" g1 (B) {mp.nstr(out['g1 B'], 4)}, (A) {mp.nstr(out['g1 A'], 4)}  ({out['seconds']} s)", flush=True)
    return out


if __name__ == "__main__":
    omegas = [int(a) for a in sys.argv[1:]] or [2, 3, 4, 5]
    res = [guard(o) for o in omegas]
    with open(os.path.join(HERE, f"he_2p_l1_k0_rows_{'_'.join(map(str, omegas))}.json"), "w") as fh:
        json.dump([{k: (mp.nstr(v, 25) if isinstance(v, mp.mpf) else v) for k, v in r.items()} for r in res], fh,
                  indent=1)
