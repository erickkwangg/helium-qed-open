"""W3c run 21 (blind): diagnostics before rule HE-E3 (NOTES.md section 31). No integral of helium rows over k.

  rows OMEGA OMEGA_PSI LADDER   k R_N/10 of 2³S at k = 1 024 to 65 536 (off the rule's grid) on he_pl3.PL3(OMEGA_PSI,
                                OMEGA, OMEGA, LADDER), LADDER densex or halfx (half + 7680, 10240, 15360, 20480), by
                                he_pl3_reach.main (run as /tmp/w3c/diag_rows.py in run 21; the same code)
  beta                          (after the rule's push) the same rows at omega_psi 6 and 7 with a free B3 correction:
                                y gains beta k, beta = B3(true) - B3(used), for the rule's constants and for ALT
  fits                          the stored densex rows at omega_psi 7 (he_pl3_reach_output.txt, run 19) with psi's own
                                constants (he_el3.CONSTANTS[7]): y = k^1.5 Rs fitted by E + (G + H ln k)/sqrt k + I/k
                                with and without a constant offset delta0 in k R_N/10 (the term delta0 k^1.5 in y)

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el3_diag.py rows 6 7 densex
      python helium/checks/w3c/he_el3_diag.py fits
      python helium/checks/w3c/he_el3_diag.py beta
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def rows(omega, omega_psi, ladder):
    import he_pl3 as h3
    import he_pl3_reach as hr
    h3.LADDERS.update(hr.LADDERS)
    h3.LADDERS["halfx"] = h3.lk_he.STEEP_HALF + ["7680", "10240", "15360", "20480"]
    hr.LADDERS[ladder] = h3.LADDERS[ladder]
    hr.main(omega, omega_psi, ladder, ks=["1024", "2896", "4096", "5793", "8192", "16384", "65536"])


def fits():
    import he_el3
    mp.mp.dps = 30
    txt = open(os.path.join(HERE, "he_pl3_reach_output.txt")).read().split("\n")
    i0 = [i for i, line in enumerate(txt) if line.startswith("omega_psi 7")][0]
    rr = {}
    for line in txt[i0 + 3:i0 + 24]:
        p = line.split()
        rr[mp.mpf(p[0])] = mp.mpf(p[2])
    c = he_el3.consts(7)
    pts = [(k, k ** mp.mpf("1.5") * (rr[k] - c["A3"] - c["B3"] / mp.sqrt(k) - (c["C3"] * mp.log(k) + c["D3"]) / k))
           for k in sorted(rr)]
    print("densex, omega 5, omega_psi 7 (stored rows), psi's own constants: y = k^1.5 Rs")
    print("  " + "  ".join(f"{int(k)}: {mp.nstr(y, 7)}" for k, y in pts))
    for lo, hi in ((300, 4100), (300, 8192), (300, 16384), (700, 16384), (300, 65536), (128, 65536)):
        sel = [p for p in pts if lo <= p[0] <= hi]
        for form in ("EGHI", "EGHI+d"):
            if len(sel) <= len(he_el3.design(form, mp.mpf(2))):
                continue
            sol, T, rms = he_el3.fit_tail(sel, form)
            d0 = mp.nstr(sol[4], 6) if form == "EGHI+d" else "-"
            print(f"  {form:6s} k {lo} to {hi} (n {len(sel)}): E {mp.nstr(sol[0], 7)}  G {mp.nstr(sol[1], 6)}  "
                  f"H {mp.nstr(sol[2], 6)}  I {mp.nstr(sol[3], 6)}  delta0 {d0}  rms {mp.nstr(rms, 3)}")


def beta():
    import he_el3
    mp.mp.dps = 30
    txt = open(os.path.join(HERE, "he_pl3_reach_output.txt")).read().split("\n")
    for om in (7, 6):
        i0 = [i for i, line in enumerate(txt) if line.startswith(f"omega_psi {om}")][0]
        rr = {}
        for line in txt[i0 + 3:i0 + 24]:
            p = line.split()
            rr[mp.mpf(p[0])] = mp.mpf(p[2])
        for lab, alt in (("rule's constants", False), ("ALT (cusp B3, C3)", True)):
            c = he_el3.consts(om, alt)
            pts = [(k, k ** mp.mpf("1.5") * (rr[k] - c["A3"] - c["B3"] / mp.sqrt(k) - (c["C3"] * mp.log(k) + c["D3"]) / k))
                   for k in sorted(rr)]
            for lo, hi in ((300, 16384), (128, 16384), (300, 32768)):
                sel = [q for q in pts if lo <= q[0] <= hi]
                A = mp.matrix([he_el3.design("EGHI+d", k) + [k] for k, _ in sel])
                sol, res = mp.qr_solve(A, mp.matrix([y for _, y in sel]))
                _, _, rms0 = he_el3.fit_tail(sel)
                print(f"omega_psi {om} {lab:18s} k {lo} to {hi} (n {len(sel)}): beta {mp.nstr(sol[5], 4)}  delta0 "
                      f"{mp.nstr(sol[4], 5)}  E {mp.nstr(sol[0], 6)}  rms {mp.nstr(res / mp.sqrt(len(sel)), 3)} "
                      f"(without beta {mp.nstr(rms0, 3)})")


if __name__ == "__main__":
    if sys.argv[1] == "beta":
        beta()
    elif sys.argv[1] == "rows":
        rows(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    else:
        fits()
