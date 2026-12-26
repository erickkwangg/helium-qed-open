"""W3c (blind checker), run 74: the simple-pole coefficient alpha' of P_ver's 2³S double pole in 2³P, recomputed with W3c's
2³S code (NOTES.md section 88; section 87's item 2). Blind to the lead (section 0). Values on finite bases are estimates;
the comparison is between two codes, two bases and two regularized forms for one exact quantity. No integral over k, no
value of E_L1, no QED number.

Section 87 (run 73, he_2p_verk.py) takes alpha' from the ³S channel matrices of 2³P's problem (form (B), H_B(E_s), with
the reduced resolvent on the channel basis chan_for(omega)). For the exact states, with s the 2³S state, Phi the 2³P
state and H^(4) = H_B(E_s) + {H - E_s, Q_B(E_s)} - (1/2)(H - E_s)^2,

    alpha' / (2 A) = <delta psi(2³S)|P Phi> / <s|P Phi>,   delta psi(2³S) = (E_s - H)'^-1 H^(4) s
                                                                         = delta psi_A - (Q - <Q>) s,

A = W_S c^2/N the 2³S residue of P(k) (section 49) and delta psi_A = (E_s - H)'^-1 (H_A - <H_A>) s in YPP18's form (A)
(H_A s = H_B(E_s) s for the exact s, run 69's identity). The ratio does not depend on any normalization or sign.

Here the right side comes from run 23's and 24's 2³S code, which never saw 2³P's channels:
  s = S(omega_psi) on its own basis (he_ea.PsiSide), delta psi_A on R(mmax; 8) + D5 by run 23's bordered solve
  (he_pl1_a.response_side, with run 23's stored source vector), and with Phi = sum_m x_m F_m (he_2p_dpsi.State; R3c's
  ³Pᵒ functions F_m = x1 phi_m - x2 phi~_m)
      b_Phi = sum_m x_m <F_m|grad s>,  d_Phi = sum_m x_m <F_m|grad delta psi_A>  (R3c's po.b_vector),
      q_Phi = sum_m x_m <F_m|grad((Q - <Q>) s)>  (run 24's q_side, by parts),
  so that, since <f|grad Phi> = -<grad f|Phi> for every f here, the ratio is t = (d_Phi - q_Phi) / b_Phi.
Exact checks on the same numbers: q_side with Q -> 1 equals po.b_vector on Phi's basis (two codes for b), and
<s|delta psi_A> = 0 (the bordered solve's constraint).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_alpha.py [OMEGA_PSI MMAX] ...
      (pairs of the 2³S side; default 7 10 8 10 8 12 9 10; the 2³P side omega 2 to 6)
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_pl1_a as pa  # noqa: E402  (run 24: delta psi_A of 2³S, q_side)
import he_2p_dpsi as dp  # noqa: E402  (the shared 2³P states)

ea, hp, po = pa.ea, pa.hp, pa.po
OMEGAS = (2, 3, 4, 5, 6)
ROWS = os.path.join(HERE, "he_2p_verk_rows")


def _mpf(v):
    if isinstance(v, flint.arb):
        return mp.mpf(v.mid().str(ea.DPS + 10, radius=False))
    if isinstance(v, mp.mpf):
        return v
    return hp._mpf(v)


def side_2s(omega_psi, mmax, ndeep=5):
    """s = S(omega_psi) and delta psi_A on R(mmax; 8) + D_ndeep, as he_pl1_a.rows (run 23's stored source vector)."""
    mp.mp.dps = ea.DPS
    path = os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R{mmax}_8_D{ndeep}.json")
    with open(path) as fh:
        dd = json.load(fh)
    bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(dd["keys"], dd["b"])}
    ps = ea.PsiSide(omega_psi)
    ps.e1 = mp.fsum(hp._mpf(x) * bmap[ea.key(f)] for x, f in zip(ps.x, ps.basis)) / ps.norm
    prims = ea.family(mmax, True, ea.DEEP[:ndeep])
    rs = pa.response_side(ps, prims, [bmap[ea.key(f)] for f in prims])
    return ps, prims, rs


def side_small(omega_psi=3, m=5):
    """As side_2s on small sets (he_pl1_a.small's): s = S(omega_psi), delta psi_A on S(m), the source computed here."""
    mp.mp.dps = ea.DPS
    ps = ea.PsiSide(omega_psi)
    prims = list(ea.hylleraas_set(m, "5/2", "4/5", triplet=True))
    bA = ea.b_vector(prims, ps)
    ps.e1 = mp.fsum(hp._mpf(x) * v for x, v in zip(ps.x, ea.b_vector(ps.basis, ps))) / ps.norm
    return ps, prims, pa.response_side(ps, prims, bA)


def ratio(omega, ps, prims, rs):
    """t = <delta psi(2³S)|P Phi> / <s|P Phi> on the shared 2³P state at omega, with the exact checks."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    st = dp.State(omega)
    fb, xq = st.basis, st.xq
    b = po.b_vector(fb, ps.basis, ps.x)
    old = flint.ctx.prec
    flint.ctx.prec = 640
    try:
        d = po.b_vector(fb, prims, rs["c"])
    finally:
        flint.ctx.prec = old
    ps.register()
    c, bq, Qav = pa.q_side(ps, fb)
    x = [_mpf(v) for v in xq]
    bm = [_mpf(v) for v in b]
    b_phi = mp.fsum(xi * bi for xi, bi in zip(x, bm))
    d_phi = mp.fsum(xi * _mpf(di) for xi, di in zip(x, d))
    q_phi = mp.fsum(xi * (ci - Qav * bi) for xi, ci, bi in zip(x, c, bm))
    return {"omega": omega, "n_phi": len(fb), "b_Phi": b_phi, "d_Phi": d_phi, "q_Phi": q_phi, "<Q>_s": Qav,
            "t": (d_phi - q_phi) / b_phi, "t_A only": d_phi / b_phi,
            "Q->1 route against po.b_vector": max(abs(_mpf(e) - v) for e, v in zip(bq, bm)) / max(abs(v) for v in bm),
            "seconds": round(time.time() - t0)}


def stored(omega, ladder="none"):
    """Run 73's alpha'/(2A) and beta'/A from he_2p_verk_rows (alpha' = -alpha W_S/N, the stored 'alpha W_S/N')."""
    path = os.path.join(ROWS, f"{ladder}_w{omega}.json")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        d = json.load(fh)
    A = mp.mpf(d["A = W_S c^2/N"])
    return {"alpha'/(2A)": -mp.mpf(d["alpha W_S/N"]) / (2 * A), "A": A, "E_s": mp.mpf(d["E_s"]),
            "sizes": d["sizes"]}


def main(pairs):
    mp.mp.dps = ea.DPS
    print("W3c run 74: alpha'/(2A) of P_ver's 2³S pole in 2³P from W3c's 2³S code (run 23/24), against run 73's "
          "channel matrices (he_2p_verk_rows). Estimates on finite bases.", flush=True)
    out = []
    os.makedirs(os.path.join(HERE, "he_2p_alpha_rows"), exist_ok=True)
    for omega_psi, mmax in pairs:
        side = []
        t0 = time.time()
        ps, prims, rs = side_2s(omega_psi, mmax)
        print(f"\n2³S side: s = S({omega_psi}) (N {len(ps.basis)}, E {mp.nstr(ps.E, 20)}), delta psi_A on R({mmax}; 8)"
              f" + D5 (N {rs['n']}); E'_A = {mp.nstr(rs['EA'].mid(), 15) if isinstance(rs['EA'], flint.arb) else rs['EA']};"
              f" <s|delta psi_A> / pi^2 = {mp.nstr(rs['s_dot_c'], 3)}; {round(time.time() - t0)} s", flush=True)
        print("  omega  n_Phi  t = (d - q)/b (2³S code)   d/b              q/b               run 73: alpha'/(2A)"
              "      t - run 73     (r4 ladder: t - run 73)   Q->1 route   s", flush=True)
        for omega in OMEGAS:
            r = ratio(omega, ps, prims, rs)
            s73, s73r = stored(omega), stored(omega, "r4")
            r.update({"omega_psi": omega_psi, "mmax": mmax, "E_s (2³S code)": ps.E,
                      "run 73": s73["alpha'/(2A)"] if s73 else None,
                      "run 73 r4": s73r["alpha'/(2A)"] if s73r else None})
            diff = mp.nstr(r["t"] - s73["alpha'/(2A)"], 3) if s73 else "-"
            diffr = mp.nstr(r["t"] - s73r["alpha'/(2A)"], 3) if s73r else "-"
            print(f"  {omega:5d}  {r['n_phi']:5d}  {mp.nstr(r['t'], 15):24s} {mp.nstr(r['t_A only'], 12):16s}"
                  f" {mp.nstr(r['q_Phi'] / r['b_Phi'], 12):17s} {mp.nstr(s73['alpha' + chr(39) + '/(2A)'], 15) if s73 else '-':24s}"
                  f" {diff:14s} {diffr:25s} {mp.nstr(r['Q->1 route against po.b_vector'], 2):12s} {r['seconds']}",
                  flush=True)
            side.append({k: (mp.nstr(v, 30) if isinstance(v, mp.mpf) else v) for k, v in r.items()})
        with open(os.path.join(HERE, "he_2p_alpha_rows", f"psi{omega_psi}_R{mmax}.json"), "w") as fh:
            json.dump(side, fh, indent=1)
        out += side
    return out


if __name__ == "__main__":
    args = [int(a) for a in sys.argv[1:]]
    pairs = list(zip(args[::2], args[1::2])) or [(7, 10), (8, 10), (8, 12), (9, 10)]
    main(pairs)
