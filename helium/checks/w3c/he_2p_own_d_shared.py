"""W3c (blind checker), run 44: the large-k constants of P_L2(k) for the shared helium 2³P states, each state's own
(NOTES.md section 57). Run 44 was blind to the lead (section 0). No integral over k, no QED number, no rule.

For the shared 2³P state at each omega (states.solve_state("2^3P", omega), the 60-digit rational vector of he_2p_b2.state),
this prints the state's own

    A_2(Phi)  = sum <a|v>/N                      (he_2p_own_d.d_own_p; checked against run 37's he_2p_dj route, 20 digits),
    B(Phi)    = B_2 (1 + rho)                    (he_2p_b2.constants, exact rationals; run 40's law, section 53),
    C(Phi)    = 2 pi Z 4 pi S / N = C_2 (1 + rho) (he_2p_own_d.d_own_p; checked against he_2p_b2's exact C_2 (1 + rho)),
    D(Phi)    = FP sum <a|(H - E)|c>/N + 2 gamma C (he_2p_own_d.d_own_p, section 55's route, unchanged),

with E the solver's eigenvalue (60 digits). Checks printed for every state: (R) <Phi|R>/N (zero for E = <H>), the halves
r1 < r2 and r2 < r1 of FP and of A_2 N, and the integrals of the singular coefficients against -4 pi S and 4 pi Z S. The
quadrature (he_own_d.fp_integral, double precision) is also rerun on a finer grid (`fine`) to measure its own error.
Everything here is an estimate (double-precision quadrature); nothing is proved.

The constants are also written as strings to he_2p_own_d_shared.json (run 41's proposal: a rule's guards compare numbers
to a stated tolerance, not printed lines).

Run:  python helium/checks/w3c/he_2p_own_d_shared.py [OMEGA ...]        (default 2 to 8; output he_2p_own_d_shared_output.txt)
      python helium/checks/w3c/he_2p_own_d_shared.py fine OMEGA ...     (the same on a finer quadrature grid; appended)
      python helium/checks/w3c/he_2p_own_d_shared.py reading            (run 38's and 39's stored rows of the shared states
                                                                        read with each state's own D; appended)
      python helium/checks/w3c/he_2p_own_d_shared.py density            (run 45: half against ratio-2 rows, same state)
      python helium/checks/w3c/he_2p_own_d_shared.py trial OMEGA STEEP KS  (he_2p_dj.rows with approximate solves, each
                                                                        channel solved once per k; output
                                                                        he_2p_own_d_shared_trial_output.txt)
"""
import json
import math
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402
import he_2p_b2 as b2  # noqa: E402  (sets the paths to helium/wavefunctions and R3c's code)
import he_2p_dj as dj  # noqa: E402
import he_2p_own_d as od  # noqa: E402
import he_own_d as OD  # noqa: E402
import he_pl2 as P  # noqa: E402

JSON = os.path.join(HERE, "he_2p_own_d_shared.json")
TRIAL = os.path.join(HERE, "he_2p_own_d_shared_trial_output.txt")
FINE = dict(nt=24, nr=24, tdepth=6, rdepth=10)


def a2_run37(omega):
    try:
        return b2.a2_of(omega)
    except KeyError:
        return None


def shared(omega, **kw):
    """The shared state's own constants and checks (a dict; floats and exact rationals)."""
    t0 = time.time()
    st, x = b2.state(omega)
    E = Fraction(st.energy.mid().str(60, radius=False))
    co = b2.constants(st.basis, x)
    _, _, V = dj.state_functions(st.basis, x)
    t1 = time.time()
    out = od.d_own_p(V, E, 2, verbose=False, **kw)
    out.update(omega=omega, N_P=len(st.basis), E=E, co=co, state_s=t1 - t0)
    return out


def describe(o, label=""):
    co = o["co"]
    B = co["B2"] * (1 + co["rho_m"])
    cref = co["C2"] * (1 + co["rho_m"])
    a37 = a2_run37(o["omega"])
    print(f"omega {o['omega']}{label}: N_P {o['N_P']}, E = {mp.nstr(mp.mpf(o['E'].numerator) / o['E'].denominator, 15)}; "
          f"rho = {mp.nstr(co['rho_m'], 8)}   (state {o['state_s']:.1f} s, {o['monomials']} monomials, build "
          f"{o['build s']:.1f} s, quadrature {o['quad s']:.1f} s)")
    print(f"    (R) <Phi|R>/N = {o['psiR/N']:.1e}; halves of FP {o['halves FP'][0]:.10f}, {o['halves FP'][1]:.10f}; of A_2 N "
          f"{o['halves A2'][0]:.10f}, {o['halves A2'][1]:.10f}; N = {o['N']:.12f} (exact pi^2 x {mp.nstr(P._mpf(co['N']), 13)}"
          f" = {float(P._mpf(co['N'])) * math.pi ** 2:.12f})")
    a2s = (f"run 37's he_2p_dj route {mp.nstr(a37, 15)}: difference {o['A2'] - float(a37):.1e}" if a37 is not None
           else "run 37 has no value at this omega")
    print(f"    (A) A_2 = {o['A2']:.13f}; {a2s}")
    print(f"    (C) C(Phi) = {o['C']:.13f}; he_2p_b2's C_2 (1 + rho) = {mp.nstr(cref, 14)}: difference {o['C'] - float(cref):.1e};"
          f" singular coefficients: c2 {o['c2 check']:.1e}, c1 {o['c1 check']:.1e}")
    print(f"    B(Phi) = B_2 (1 + rho) = {mp.nstr(B, 14)}  (B_2 = {mp.nstr(co['B2'], 14)})")
    print(f"    FP/N = {o['FP/N']:.10f}, 2 gamma C = {2 * OD.GAMMA * o['C']:.10f}:  D(Phi) = {o['D']:.10f}", flush=True)


def record(o):
    co = o["co"]
    data = json.load(open(JSON, encoding="utf-8")) if os.path.exists(JSON) else {}
    data[str(o["omega"])] = {
        "N_P": o["N_P"], "E": mp.nstr(mp.mpf(o["E"].numerator) / o["E"].denominator, 30),
        "A2": repr(o["A2"]), "B": mp.nstr(co["B2"] * (1 + co["rho_m"]), 20), "C": repr(o["C"]),
        "C_exact": mp.nstr(co["C2"] * (1 + co["rho_m"]), 20), "D": repr(o["D"]), "FP/N": repr(o["FP/N"]),
        "rho": mp.nstr(co["rho_m"], 20), "B2": mp.nstr(co["B2"], 20), "C2": mp.nstr(co["C2"], 20),
        "grid": "he_own_d default (nt 16, nr 16, tdepth 4, rdepth 8)",
        "made_by": "python helium/checks/w3c/he_2p_own_d_shared.py (W3c run 44)"}
    with open(JSON, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)
        fh.write("\n")


def main(omegas):
    mp.mp.dps = 40
    print("# python helium/checks/w3c/he_2p_own_d_shared.py " + " ".join(str(o) for o in omegas) + "   (W3c run 44; blind;"
          " the shared 2³P states' own A_2, B, C, D of P_L2; estimates, double-precision quadrature on he_own_d's default grid)",
          flush=True)
    prev = None
    for om in omegas:
        o = shared(om)
        describe(o)
        if prev is not None and prev["omega"] == om - 1:
            print(f"    steps from omega {om - 1}: A_2 {o['A2'] - prev['A2']:.3e}, C {o['C'] - prev['C']:.3e}, "
                  f"D {o['D'] - prev['D']:.4e}")
        record(o)
        prev = o


def fine(omegas):
    mp.mp.dps = 40
    print("# python helium/checks/w3c/he_2p_own_d_shared.py fine " + " ".join(str(o) for o in omegas) + f"   (W3c run 44; the"
          f" same on a finer quadrature grid {FINE}; the change measures the default grid's error)", flush=True)
    data = json.load(open(JSON, encoding="utf-8")) if os.path.exists(JSON) else {}
    for om in omegas:
        o = shared(om, **FINE)
        describe(o, " (fine grid)")
        if str(om) in data:
            d0 = data[str(om)]
            print(f"    fine minus default: A_2 {o['A2'] - float(d0['A2']):.1e}, C {o['C'] - float(d0['C']):.1e}, "
                  f"FP/N {o['FP/N'] - float(d0['FP/N']):.1e}, D {o['D'] - float(d0['D']):.1e}", flush=True)
            data[str(om)]["D_fine"] = repr(o["D"])
            data[str(om)]["A2_fine"] = repr(o["A2"])
    with open(JSON, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)
        fh.write("\n")


def reading():
    """Run 38's and 39's stored steep-ladder rows of the shared states (he_2p_dj_steep_output.txt), and run 44's trials
    (he_2p_own_d_shared_trial_output.txt), read with each state's own
    A_2 (run 37's, as stored with the rows; this file's own for omega 7 and 8), B = B_2 (1 + rho), C(Phi) and D(Phi): y(k) = sqrt k [D_eff(k) - D(Phi)],
    D_eff = k (k P - A_2 - B/sqrt k) - C ln k, and three-point fits D + (E + F ln k)/sqrt k with D free."""
    mp.mp.dps = 40
    data = json.load(open(JSON, encoding="utf-8"))
    print(f"# python helium/checks/w3c/he_2p_own_d_shared.py reading   (W3c run {os.environ.get('W3C_RUN', '44')}; run 38's, 39's"
          " and later stored trials of the shared states read with the state's own A_2, B, C and D; readings, not part of any"
          " rule)")
    trials = b2.parse_trials()
    if os.path.exists(TRIAL):
        trials += b2.parse_trials(TRIAL)
    for header, om, rows in trials:
        d = data.get(str(om))
        if d is None:
            continue
        try:
            A2 = b2.a2_of(om)                       # run 37's 20 digits, stored with the rows
        except KeyError:
            A2 = mp.mpf(d["A2"])                   # omega 7 and 8: this file's A_2 (equal to run 37's to 1e-13 where both exist)
        B, C, D = mp.mpf(d["B"]), mp.mpf(d["C"]), mp.mpf(d["D"])
        ks = [k for k in sorted(rows) if k >= 100]          # the large-k rows only
        kf = {k: mp.mpf(k.numerator) / k.denominator for k in ks}
        de = {k: kf[k] * (rows[k] - A2 - B / mp.sqrt(kf[k])) - C * mp.log(kf[k]) for k in ks}
        print(f"  [{header}]  omega {om}: D(Phi) = {mp.nstr(D, 8)}")
        print("    k:                  " + "".join(f"{str(k):>10s}" for k in ks))
        print("    D_eff(k):           " + "".join(f"{mp.nstr(de[k], 6):>10s}" for k in ks))
        print("    sqrt k (D_eff - D): " + "".join(f"{mp.nstr(mp.sqrt(kf[k]) * (de[k] - D), 5):>10s}" for k in ks))
        fits = []
        for lo in range(len(ks) - 2):
            sel = ks[lo:lo + 3]
            A = mp.matrix([[1, 1 / mp.sqrt(kf[k]), mp.log(kf[k]) / mp.sqrt(kf[k])] for k in sel])
            sol = mp.lu_solve(A, mp.matrix([de[k] for k in sel]))
            fits.append((sel, sol[0]))
        print("    D from D + (E + F ln k)/sqrt k on three k: "
              + ", ".join(f"{s[0]}-{s[-1]}: {mp.nstr(v, 6)}" for s, v in fits), flush=True)


def density():
    """Run 45: the half ladder against the ratio-2 ladder on the same state (omega 5 and 6, run 44's and 45's trials):
    k P_L2(half) - k P_L2(r2) at each common k, and the same in y = k^1.5 (k P - ...), i.e. times k^1.5."""
    mp.mp.dps = 40
    trials = b2.parse_trials(TRIAL)
    by = {}
    for header, om, rows in trials:
        lad = "half" if ",15," in header else "r2" if ",20,40," in header else None
        if lad:
            by[(om, lad)] = rows
    print(f"# python helium/checks/w3c/he_2p_own_d_shared.py density   (W3c run {os.environ.get('W3C_RUN', '45')}; the half"
          " ladder against the ratio-2 ladder on the same state, from the stored trials; readings, not part of any rule)")
    for om in sorted({o for o, _ in by}):
        if (om, "half") not in by or (om, "r2") not in by:
            continue
        h, r = by[(om, "half")], by[(om, "r2")]
        ks = sorted(set(h) & set(r))
        print(f"  omega {om} (steep degree {om - 1}): k, half - r2 in k P_L2, and in y = k^1.5 (k P_L2 - ...)")
        for k in ks:
            kf = mp.mpf(k.numerator) / k.denominator
            d = h[k] - r[k]
            print(f"    k = {str(k):>7s}: {mp.nstr(d, 4):>11s}   y: {mp.nstr(d * kf ** mp.mpf('1.5'), 4):>10s}", flush=True)


def trial(omega, steep, ks, alg="approx", prec=384):
    """he_2p_dj.rows on the shared state at omega, with two changes for speed (a trial outside any rule): the 3Pe and 3De
    solves are done once per k (rows did them twice, once for the pole-plus-smooth sum and once for the plain sum, where
    they cancel in the (a) check, which therefore tests the 3S channel alone), and every solve uses FLINT's `alg`
    ("approx": midpoints only, no error bounds; run 43 found it 6 times faster than the certified solve, and equal to
    1e-96 in k P_L2 on a model basis at omega 6). Prints the rows in he_2p_dj.rows's format, so b2.parse_trials reads them."""
    import flint
    import he_2p_channels as hc
    import he_2p_pk as pk
    from states import STATE_SETUPS
    hp = P
    mp.mp.dps = hp.DPS
    t0 = time.time()
    ch = pk.Channels(omega, prec=prec, steep=steep)
    chan = hc.chan_for(omega, STATE_SETUPS["2^3P"]["sets"], 0, steep=steep)
    pb = ch.st.basis
    x = []
    for v in ch.st.x:
        fr = Fraction(v.str(60, radius=False))
        x.append(b2.Q(fr.numerator, fr.denominator))
    dj.set_state(pb, x)
    t1 = time.time()
    dv = {L: dj.d_vector(L, basis) for L, basis in chan.items()}
    t2 = time.time()
    p2, ir = dj.state_scalars()

    def solve(M, rhs):
        return M.solve(rhs, algorithm=alg)

    with ch._ctx():
        N = ch.N
        dd, ll = {}, {}
        for L, basis in chan.items():
            dd[L] = flint.arb_mat([[flint.arb(mp.nstr(v, hp.DPS + 5))] for v in dv[L]])
            ll[L] = flint.arb_mat(hc.source_matrix(L, basis, pb, "len")) * flint.arb_mat([[v] for v in ch.st.x])
        d = ch.data["S"]
        cD = (d["s"].transpose() * dd["S"])[0, 0]
        dperp = dd["S"] - d["Ss"] * cD
        AD = hc.WEIGHTS["S"] * d["c"] * cD / N

        def plain(L, k):
            e = ch.data[L]
            M = e["H"] - (ch.E - k) * e["S"]
            return -hc.WEIGHTS[L] * (dd[L].transpose() * solve(M, e["b"]))[0, 0] / N

        def smooth_s(k):
            M = d["H"] - (ch.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
            return -hc.WEIGHTS["S"] * (dperp.transpose() * solve(M, d["bperp"]))[0, 0] / N

        print(f"omega {omega}: N_P {len(pb)}, channel sizes " + ", ".join(f"{L} {e['n']}" for L, e in ch.data.items())
              + f"; k0 = {ch.k0.str(12)}; d vectors in {t2 - t1:.1f} s (state {t1 - t0:.1f} s); solves: {alg}", flush=True)
        print(f"  residue of P(k): A = {ch.A.str(12)}; of P_L2(k): A_D = W_S c c_D / N = {AD.str(15)} "
              f"(c = {d['c'].str(12)}, c_D = {cD.str(12)})", flush=True)
        delta = flint.arb("1e-30")
        side = [(ch.k0 - k) * plain("S", k) for k in (ch.k0 - delta, ch.k0 + delta)]
        print(f"  (b) A_D from plain solves at k0 -+ 1e-30: {((side[0] + side[1]) / 2).str(15)}; minus A_D: "
              f"{((side[0] + side[1]) / 2 - AD).str(3)}", flush=True)
        mixed = sum((hc.WEIGHTS[L] * (dd[L].transpose() * solve(ch.data[L]["S"], ll[L]))[0, 0] for L in chan),
                    flint.arb(0)) / N
        guard = flint.arb(mp.nstr(mp.mpf(5) / 4 * p2 + 2 * ir, hp.DPS)) / N
        for name in ks:
            tk = time.time()
            k = pk.kval(name, ch.k0)
            pe, de = plain("Pe", k), plain("De", k)
            sm = smooth_s(k) + pe + de
            tot = AD / (ch.k0 - k) + sm
            ps = plain("S", k)
            line = (f"  k = {name:>6s}: P_L2 = {tot.str(15)}  (smooth part {sm.str(12)}); (a) minus the plain solves "
                    f"{(tot - (ps + pe + de)).str(3)}")
            if name == "0":
                line += (f"\n  (c) k = 0: solve {tot.str(15)}, mixed {mixed.str(15)}, (5/4)<p1^2 + p2^2>/N + 2<1/r>/N = "
                         f"{guard.str(15)}; solve minus guard {(tot - guard).str(3)}, mixed minus guard {(mixed - guard).str(3)}")
            else:
                line += f"; k P_L2 = {(k * tot).str(12)}"
            print(line + f"  ({time.time() - tk:.0f} s)", flush=True)
        lim = -sum((hc.WEIGHTS[L] * (dd[L].transpose() * solve(ch.data[L]["S"], ch.data[L]["b"]))[0, 0] for L in chan),
                   flint.arb(0)) / N
        print(f"  (d) basis limit of k P_L2: -sum_L W_L d^T S^-1 b / N = {lim.str(12)}  ({time.time() - t0:.1f} s)", flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "fine":
        fine([int(a) for a in args[1:]])
    elif args and args[0] == "reading":
        reading()
    elif args and args[0] == "density":
        density()
    elif args and args[0] == "trial":
        print(f"# python helium/checks/w3c/he_2p_dj.py rows {args[1]} {args[2]} {args[3]}   (W3c run "
              f"{os.environ.get('W3C_RUN', '44')}, by"
              f" he_2p_own_d_shared.py trial; a trial outside any rule; approximate solves)", flush=True)
        trial(int(args[1]), tuple(args[2].split(",")), dj.KS + tuple(args[3].split(",")))
    else:
        main([int(a) for a in args] or [2, 3, 4, 5, 6, 7, 8])
