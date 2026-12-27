"""W3c run 113: P_ver's ³Pᵉ and ³Dᵉ source gaps of 2³P with Phi's omega decoupled from the channels' (rule HE2P-E1's
draft, NOTES.md section 128's open item 1; section 129). Blind to the lead (section 0).

P_ver's code builds Phi and the channels at one omega (he_2p_verk.channel_data: dp.State(omega) and chan_for(omega,
...)), and every basis study of P_L1 was at omega 4. Section 128 asks whether the rule may take Phi at a high omega_Phi
(7 or more, for delta psi and D1) with the channels at a lower omega_ch, where the rows are cheaper. Section 113's cheap
guard measures what a channel basis misses of P_ver's source without H_B: the gap
    c_L(Phi) - c_L(basis),   c_L(basis) = W_L b^T S^-1 b/(2N),   b = <chi|P|Phi> on the basis (the velocity source),
with c_L(Phi) the closed form on Phi directly (he_2p_ver_pe_v.exact_c: W_L |Psi_L|^2/(2N)), which every basis's c_L
approaches from below. Here Phi = Phi(omega_Phi) and the basis is the draft's at omega_ch on r2xa (he_el1p_design's
set variants): ³Pᵉ chan_for's plus the sets (5, 3/5), (5, 2) and (5/4, 2) to degree omega_ch; ³Dᵉ those and (5/2, 2);
³S (added after the first push) he_2p_pwf_cap's cap1 c2 with one extra power (section 117 item 1; 842 functions at
omega_ch 4).
The routes are he_2p_ver_pe_v.proj's and he_2p_ver_pe_tail.proj_de's, with Phi's omega an argument of its own; for
omega_ch = omega_Phi they are those functions' (a check against the stored values of run 112). No H_B, no row, no
integral over k, no value of E_L1, no QED number. Estimates on finite bases.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_dec.py CHANNEL OMEGA_PHI OMEGA_CH [OMEGA_CH ...]
      (CHANNEL S, Pe or De; 2 to 4.5 minutes and 1.4 to 5.6 GB per job here; printouts kept in he_el1p_dec_output.txt)
      python helium/checks/w3c/he_el1p_dec.py table   (reads the kept printouts; output he_el1p_dec_table_output.txt)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402


def gaps(L, omega_phi, omegas_ch, ladder="r2xa", prec=None):
    """{omega_ch: (functions, c_L(basis), gap, seconds)} and the exact c_L(Phi(omega_Phi))."""
    import flint
    import he_2p_channels as C
    import he_2p_pwf as pw
    import he_2p_ver_pe_tail as vpt
    import he_2p_ver_pe_v as vpv
    import he_el1p_design as des
    assert L in ("S", "Pe", "De")
    t0 = time.time()
    ex = vpv.exact_c(omega_phi)
    vk = vpv.vl.vk
    prec = vk.PREC if prec is None else prec
    mp.mp.dps = vk.ea.DPS
    st = vk.dp.State(omega_phi)
    X = (st.vec.V[1], st.vec.V[2])
    N = vk.hv.vec_dot(X, X)
    xq = flint.fmpq_mat([[x] for x in st.xq])
    steep = pw.LADDERS[ladder]
    print(f"Phi({omega_phi}): {len(st.basis)} functions, E {mp.nstr(st.E, 15)}; c_{L}(Phi) on Phi directly "
          f"{mp.nstr(ex['c'][L], 22)} (check |Psi_0|^2 + |Psi_1|^2 - N <P^2> = {mp.nstr(ex['check'], 3)}); "
          f"{time.time() - t0:.0f} s", flush=True)
    out = {}
    for om in omegas_ch:
        t1 = time.time()
        if L == "S":
            import he_2p_pwf_cap as cap
            variant = "cap1 c2 extra1"
            with cap.Swapped(1, 1, 2):
                basis = C.chan_for(om, vk.ver.SETS, 1, steep=steep)["S"]
            assert C.chan_for is vpv.ORIGINAL
        else:
            variant = des.set_variants(om)[0 if L == "Pe" else 1]
            extra, adds = vpv.parse(variant)
            if L == "Pe":
                with vpv.OnlyPe(adds):
                    basis = C.chan_for(om, vk.ver.SETS, extra, steep=steep)["Pe"]
                assert C.chan_for is vpv.ORIGINAL
            else:
                basis = vpt.de_basis(om, vk.ver.SETS, extra, steep, adds)
        _, S = C.channel_matrices(L, basis)
        b = C.source_matrix(L, basis, st.basis, "vel") * xq
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            ba = flint.arb_mat(b)
            z = flint.arb_mat(S).solve(ba, algorithm="approx")
            c = flint.arb(C.WEIGHTS[L]) * (ba.transpose() * z)[0, 0] / (2 * vk._a(N))
            cm = mp.mpf(c.mid().str(30, radius=False))
        finally:
            flint.ctx.prec = old
        out[om] = (len(basis), cm, ex["c"][L] - cm, time.time() - t1)
        print(f"  {L} Phi({omega_phi}) on the omega {om} {ladder} basis {variant}: {len(basis)} functions, c_{L} "
              f"{mp.nstr(cm, 22)}, gap {mp.nstr(ex['c'][L] - cm, 6)} ({out[om][3]:.0f} s)", flush=True)
    return ex, out


OUT = os.path.join(HERE, "he_el1p_dec_output.txt")
# section 117: the ³S channel's tail factor per unit gap at omega 4 with EFGHI on (300, 1e4), 2.0e7 to 2.3e7
# (he_2p_ver_s_tail_output.txt lines 114 to 117, item 6), which gave 0.019 to 0.023 in I1 for the gap 9.657e-10
K_TOTAL_S = (2.0e7, 2.3e7)
STORED_W5 = os.path.join(HERE, "he_el1p_design_gaps_output.txt")     # run 112's coupled omega 5 printouts


def read_output(path=OUT):
    """From the kept printouts: exact {(L, omega_Phi): c_L(Phi)} and {(L, omega_Phi, omega_ch): (n, c_L, gap)}."""
    import re
    mp.mp.dps = 30
    text = open(path, encoding="utf-8").read()
    exact, rows = {}, {}
    for om, L, c in re.findall(r"\nPhi\((\d)\): \d+ functions, E \S+; c_(S|Pe|De)\(Phi\) on Phi directly (\S+) ", text):
        exact[(L, int(om))] = mp.mpf(c)
    for L, om, och, n, c, g in re.findall(r"\n  (S|Pe|De) Phi\((\d)\) on the omega (\d) r2xa basis .+?: (\d+) functions, "
                                          r"c_\w+ (\S+), gap (\S+) \(", text):
        rows[(L, int(om), int(och))] = (int(n), mp.mpf(c), mp.mpf(g))
    return exact, rows


def stored_w5_pe_sets():
    """Run 112's c_Pe of the three-set basis at omega 5 with Phi(5) (he_el1p_design_gaps_output.txt), as a string."""
    import re
    text = open(STORED_W5, encoding="utf-8").read()
    return re.search(r"set:5,3/5@5\+set:5,2@5\+set:5/4,2@5: 770 functions, c_Pe (\S+), gap", text).group(1)


def print_table(path=OUT):
    exact, rows = read_output(path)
    print("W3c run 113: P_ver's source gaps c_L(Phi(omega_Phi)) - c_L(basis at omega_ch), the draft's set bases on r2xa "
          "(he_el1p_dec_output.txt; the coupled omega 4 gaps are run 97's and 99's, NOTES.md section 128). Estimates.")
    import he_el1p_design as des
    for key in sorted(rows):
        n, c, g = rows[key]
        if key[0] == "S":           # section 115's bound is ³Pᵉ's and ³Dᵉ's; ³S's term is section 117's, below
            print(f"  S Phi({key[1]}) on omega {key[2]}: {n} functions, gap {mp.nstr(g, 5)}")
            continue
        bnd = ", ".join(f"A {a} ({f}) {float(g) * des.K_BELOW * a:.2e}" for f, a in des.A_BY_FORM.items())
        print(f"  {key[0]} Phi({key[1]}) on omega {key[2]}: {n} functions, gap {mp.nstr(g, 5)}; section 115's bound "
              f"gap x K_below x A: {bnd}")
    for key in sorted(k for k in rows if k[0] == "S"):
        g = rows[key][2]
        print(f"  S Phi({key[1]}) on omega {key[2]}: section 117's term gap x K_total, K_total {K_TOTAL_S[0]:.1e} to "
              f"{K_TOTAL_S[1]:.1e} (EFGHI): {float(g) * K_TOTAL_S[0]:.2e} to {float(g) * K_TOTAL_S[1]:.2e}")
    for L in ("S", "Pe", "De"):
        oms = sorted(och for (l, om, och) in rows if l == L and om == 7)
        for a, b in zip(oms[:-1], oms[1:]):
            print(f"  {L} Phi(7): gap on omega {a} / gap on omega {b} = "
                  f"{mp.nstr(rows[(L, 7, a)][2] / rows[(L, 7, b)][2], 4)}")
    return exact, rows


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "table":
        print_table()
        raise SystemExit(0)
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    print(f"W3c run 113, he_el1p_dec.py {' '.join(sys.argv[1:])}: P_ver's source gap with Phi at omega_Phi and the "
          "channel basis at omega_ch (NOTES.md section 129; estimates)", flush=True)
    gaps(sys.argv[1], int(sys.argv[2]), [int(x) for x in sys.argv[3:]])
