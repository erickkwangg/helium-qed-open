"""W3c (blind checker), run 58: the subtracted form's plateau of P_L3 at k = 0 for 2³P, T + W, against YPP18 appendix C's
F3 = <E - V - 1/(5r)> on the same state Phi, assembled from W3c's own reading outputs (NOTES.md sections 70 and 71).

    T = sum over ³Fᵒ, ³Dᵒ, ³Pᵒ of (3/10) w_L sigma^T (H - E S)^-1 sigma / N    (he_2p_sub.py readings, "subtracted")
    W = sum over ³S, ³Pᵉ, ³Dᵉ of -(1/5) W_L eta^T (H - E S)^-1 zeta / N        (he_2p_sub_even.py readings, "sub")

Both are estimates on finite bases (T is a lower bound in ³Fᵒ and ³Dᵒ, NOTES.md section 67). Appendix C's F3 uses
H Phi = E Phi, the plateau does not (its split of P_L3 is exact on any Phi), so T + W - F3 holds the bases' errors and
terms in (H - E) Phi. The table (`table`) only reads numbers that W3c's own scripts printed:

    he_2p_sub_readings2_output.txt      (T readings, runs 56 and 58)
    he_2p_sub_even_readings_output.txt  (W readings, runs 57 and 58)
    he_2p_pl3_output.txt                (appendix C's F3 on each Phi, run 51)

A T or W sum is formed only where one basis choice (omega, ladder, c limit, both orders; for W, omega, ladder, extra)
covers all three channels. `main` then adds `split_values` (an empirical split of F3 into T and W parts, from the states'
exact expectation values), and the commands below compute new readings. No integral over k, no QED number.

Run:  python helium/checks/w3c/he_2p_sub_gap.py                     (the table, from the outputs above)
      python helium/checks/w3c/he_2p_sub_gap.py readt BASES_OMEGA PHI_OMEGA CHANNEL[,CHANNEL] [KAPPA ...]
          (run 58: he_2p_sub.readings on the odd bases of BASES_OMEGA with these steep rungs, on the state of PHI_OMEGA;
           its header names that state, so the table keeps the two apart)
      python helium/checks/w3c/he_2p_sub_gap.py readw OMEGA EXTRA CHANNEL[,CHANNEL] [KAPPA ...]
          (run 58: he_2p_sub_even.readings on the state of OMEGA, its even bases with EXTRA more powers)
      python helium/checks/w3c/he_2p_sub_gap.py exact OMEGA [KAPPA ...]
          (run 58: the same plateau, T + W at k = 0, on the non-interacting 1s2p state, lam = 0, which is an exact
           eigenstate of H0; see plateau_1s2p)
"""
import os
import re
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 30

T_FILE = os.path.join(HERE, "he_2p_sub_readings2_output.txt")
W_FILE = os.path.join(HERE, "he_2p_sub_even_readings_output.txt")
F3_FILE = os.path.join(HERE, "he_2p_pl3_output.txt")
T_CHANNELS = ("Fo", "Do", "Po")
W_CHANNELS = ("S", "Pe", "De")
LADDERS = {("5", "10", "40", "160", "640", "2560"): "std5",
           ("5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560"): "r2b",
           (): "none"}

_BALL = r"\[([-+0-9.e]+) \+/- [0-9.e+-]+\]"


def ladder_name(steep):
    return LADDERS.get(tuple(steep), ",".join(steep))


def parse_t(path=T_FILE):
    """Blocks of he_2p_sub.py's main: a header 'omega W, steep ..., steep c <= M in ..., both orders B, channels ...' and
    channel lines '  Fo (N functions; ...): k = 0, subtracted (3/10) w s^T (H - E S)^-1 s / N = [x +/- r], ...'.
    A header may add 'on the state Phi of omega P' (run 58: the odd bases of omega W on another state); otherwise Phi
    is the state of omega W. Returns {(phi_omega, bases_omega, ladder, max_c, both): {channel: (n, value)}}, later
    blocks overriding earlier ones channel by channel (a rerun replaces a reading)."""
    head = re.compile(r"^omega (\d+), steep (.*?), steep c <= (\d) in .*?, both orders (True|False), channels")
    phi = re.compile(r"on the state Phi of omega (\d+)")
    line = re.compile(r"^  (Fo|Do|Po) \((\d+) functions;.*?subtracted \(3/10\) w s\^T \(H - E S\)\^-1 s / N = " + _BALL)
    out, key = {}, None
    for text in open(path, encoding="utf-8"):
        m = head.match(text)
        if m:
            steep = () if m.group(2) == "none" else tuple(s.strip() for s in m.group(2).split(","))
            mp_ = phi.search(text)
            om = int(m.group(1))
            key = (int(mp_.group(1)) if mp_ else om, om, ladder_name(steep), int(m.group(3)), m.group(4) == "True")
            continue
        m = line.match(text)
        if m and key is not None:
            out.setdefault(key, {})[m.group(1)] = (int(m.group(2)), mp.mpf(m.group(3)))
    return out


def parse_w(path=W_FILE):
    """Lines of he_2p_sub_even.readings: '  omega W, steep [...] | none, [extra E, ]CH: N functions; sub [x +/- r], ...'.
    Returns {(omega, ladder, extra): {channel: (n, value)}}."""
    line = re.compile(r"^  omega (\d+), steep (none|\[.*?\]), (?:extra (\d+), )?(S|Pe|De): (\d+) functions; sub " + _BALL)
    out = {}
    for text in open(path, encoding="utf-8"):
        m = line.match(text)
        if not m:
            continue
        steep = () if m.group(2) == "none" else tuple(re.findall(r"'([^']+)'", m.group(2)))
        key = (int(m.group(1)), ladder_name(steep), int(m.group(3) or 0))
        out.setdefault(key, {})[m.group(4)] = (int(m.group(5)), mp.mpf(m.group(6)))
    return out


def parse_f3(path=F3_FILE):
    """{omega: appendix C's F3 on Phi} from he_2p_pl3.py's report blocks ('omega W (N_P ...' then '... appendix C's F3 =
    <E - V - 1/(5r)> on Phi: [x +/- r]')."""
    head = re.compile(r"^omega (\d+) \(N_P")
    line = re.compile(r"appendix C's F3 = <E - V - 1/\(5r\)> on Phi: " + _BALL)
    out, omega = {}, None
    for text in open(path, encoding="utf-8"):
        m = head.match(text)
        if m:
            omega = int(m.group(1))
        m = line.search(text)
        if m and omega is not None:
            out[omega] = mp.mpf(m.group(1))
    return out


def complete(blocks, channels):
    """The basis choices whose readings cover every channel, with their sums."""
    return {key: (sum(ch[c][1] for c in channels), {c: ch[c][0] for c in channels}, ch)
            for key, ch in blocks.items() if all(c in ch for c in channels)}


def table():
    ts = complete(parse_t(), T_CHANNELS)
    ws = complete(parse_w(), W_CHANNELS)
    f3 = parse_f3()
    rows = []
    for (om, omb, lad, mc, both), (tsum, tn, _) in sorted(ts.items()):
        if mc != 1 or both:
            continue
        for (omw, ladw, extra), (wsum, wn, _) in sorted(ws.items()):
            if omw != om or om not in f3:
                continue
            rows.append(dict(omega=om, t_bases=omb, t_ladder=lad, t_n=tn, T=tsum, w_ladder=ladw, extra=extra, w_n=wn,
                             W=wsum, TW=tsum + wsum, F3=f3[om], gap=tsum + wsum - f3[om]))
    return rows, ts, ws, f3


def split_values(omegas, prec=384):
    """Run 58, an empirical split of appendix C's F3 = E - <V> - (1/5)<1/r> on Phi (E + 4<1/r1> - (6/5)<1/r>, Z = 2) into
    a T part E - (6/5)<V> and a W part (1/5)<V_nuc> = -(4/5)<1/r1>, from the state's exact expectation values
    (states.solve_state's Q53 = <1/r1>, Q7 = <1/r>). Not derived: on the exact 1s2p state (lam 0) the W part is exactly
    (1/5)<V0> = -1 and the T part tends to E0 - (6/5)<V0> = 7/2 (plateau_1s2p), and W3c's 2³S W part (section 27) lies
    within 4e-5 of (1/5)<V_nuc>; NOTES.md section 71. Returns {omega: dict(E, F3, T, W)} (arb)."""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    from states import solve_state
    out = {}
    old = flint.ctx.prec
    for om in omegas:
        st = solve_state("2^3P", om, prec=prec)
        flint.ctx.prec = prec
        try:
            q53, q7, E = st.exact["Q53"], st.exact["Q7"], st.energy
            V = -4 * q53 + q7
            out[om] = dict(E=E, F3=E + 4 * q53 - 6 * q7 / 5, T=E - 6 * V / 5, W=-4 * q53 / 5)
        finally:
            flint.ctx.prec = old
    return out


def main(split=True):
    rows, ts, ws, f3 = table()
    print("W3c run 58: T + W, the subtracted form's plateau of P_L3 at k = 0 for 2³P, against appendix C's F3 on the same "
          "Phi (estimates; from W3c's own outputs, he_2p_sub_gap.py)")
    print("T sums (odd channels, c <= 1, one order):")
    for (om, omb, lad, mc, both), (tsum, tn, ch) in sorted(ts.items()):
        if mc == 1 and not both:
            parts = ", ".join(f"{c} {mp.nstr(ch[c][1], 10)} ({tn[c]})" for c in T_CHANNELS)
            print(f"  Phi of omega {om}, odd bases of omega {omb}, ladder {lad}: T = {mp.nstr(tsum, 10)}  [{parts}]")
    print("W sums (even channels):")
    for (om, lad, extra), (wsum, wn, ch) in sorted(ws.items()):
        parts = ", ".join(f"{c} {mp.nstr(ch[c][1], 10)} ({wn[c]})" for c in W_CHANNELS)
        print(f"  Phi of omega {om}, even bases of omega {om} + extra {extra}, ladder {lad}: W = {mp.nstr(wsum, 10)}  "
              f"[{parts}]")
    print("appendix C's F3 on Phi: " + ", ".join(f"omega {om} {mp.nstr(v, 10)}" for om, v in sorted(f3.items())))
    print("T + W - F3 (Phi's omega; T: odd bases' omega and ladder; W: even bases' extra and ladder):")
    for r in rows:
        print(f"  Phi omega {r['omega']}; T bases omega {r['t_bases']} {r['t_ladder']}; W extra {r['extra']} "
              f"{r['w_ladder']}: T + W = "
              f"{mp.nstr(r['TW'], 9)}, F3 = {mp.nstr(r['F3'], 9)}, T + W - F3 = {mp.nstr(r['gap'], 3)}")
    if not split:
        return
    # every state that has a reading or an F3 line (run 58: omega 7's W readings have no he_2p_pl3 line; split_values
    # forms F3 from the state's own expectation values there)
    sv = split_values(sorted(set(f3) | {k[0] for k in ws} | {k[0] for k in ts}))
    print("The empirical split of F3 on Phi (split_values): T_split = E - (6/5)<V>, W_split = (1/5)<V_nuc>:")
    for om, d in sorted(sv.items()):
        parsed = mp.nstr(f3[om], 12) if om in f3 else "none"
        print(f"  omega {om}: E = {d['E'].str(15)}, F3 = {d['F3'].str(12)} (parsed {parsed}), "
              f"T_split = {d['T'].str(12)}, W_split = {d['W'].str(12)}")
    print("Readings against the split (T - T_split per T basis; W - W_split per W basis):")
    for (om, omb, lad, mc, both), (tsum, tn, _) in sorted(ts.items()):
        if mc == 1 and not both and lad != "none" and om in sv:
            print(f"  T, Phi omega {om}, odd bases omega {omb} {lad}: T - T_split = "
                  f"{mp.nstr(tsum - mp.mpf(sv[om]['T'].mid().str(30, radius=False)), 3)}")
    for (om, lad, extra), (wsum, wn, _) in sorted(ws.items()):
        if om in sv:
            print(f"  W, Phi omega {om}, even bases omega {om} + extra {extra} {lad}: W - W_split = "
                  f"{mp.nstr(wsum - mp.mpf(sv[om]['W'].mid().str(30, radius=False)), 3)}")


def read_t(bases_omega, phi_omega, channels, steep):
    """Run 58: the T readings of he_2p_sub on the odd bases of bases_omega, on the state of phi_omega."""
    sys.path.insert(0, HERE)
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import he_2p_sub as sub
    from states import solve_state
    st = solve_state("2^3P", phi_omega, prec=384)
    print(f"omega {bases_omega}, steep {', '.join(steep) or 'none'}, steep c <= 1 in ³Fᵒ and ³Dᵒ, both orders False, "
          f"channels {', '.join(channels)}, on the state Phi of omega {phi_omega} (each channel printed when done)",
          flush=True)
    r = sub.readings(bases_omega, steep, channels=channels, st=st, show=sub.print_channel)
    print(f"  (N_P {r['n_p']}; E = {r['E'].str(15)})", flush=True)


def read_w(omega, extra, channels, steep):
    """Run 58: the W readings of he_2p_sub_even on the state of omega, its even bases with `extra` more powers."""
    sys.path.insert(0, HERE)
    import he_2p_sub_even as ev
    ev.readings(omega, steep, channels=channels, extra=extra)


def _shifted(H, S, E):
    """M = H - E S (exact rationals) plus (S u)(S u)^T for each exact null vector u of M. With the source orthogonal to
    those u, s^T M_shifted^-1 s is s^T M^+ s, the value on the complement (the exact level's part is zero)."""
    M = H - E * S
    num, _ = M.numer_denom()
    X, nullity = num.nullspace()
    nulls = []
    for j in range(nullity):
        u = flint.fmpq_mat([[flint.fmpq(X[i, j])] for i in range(X.nrows())])
        if not all(v == 0 for v in (M * u).entries()):
            raise ValueError("null vector check failed")
        su = S * u
        M = M + su * su.transpose()
        nulls.append(u)
    return M, nulls


def plateau_1s2p(omega=2, steep=(), others=("1", "2"), prec=384, verbose=True,
                 channels=("Fo", "Do", "Po", "S", "Pe", "De")):
    """Run 58: the plateau of P_L3 at k = 0, T + W, on the non-interacting 1s2p state Phi0 (lam = 0, Z = 2,
    E0 = -5/2), with the bases built as for the shared states (he_2p_t0.t_chan and he_2p_channels.chan_for on Phi0's
    own pair (1, 2), both orders, steep pairs (kappa, o) for o in `others`). Phi0 is an exact eigenstate of H0, so
    appendix C's F3, whose derivation uses H Phi = E Phi, applies exactly; at lam = 0 its -1/(5r) term, which comes
    with the repulsion, is taken to vanish (an assumption, not tested here), leaving <E0 - V0> = -E0 = 5/2 by the
    virial theorem. Two channels hold an exact level at E0: ³Pᵒ (Phi0 itself) and ³S (1s2s, degenerate with 1s2p at
    lam = 0); there H0 - E0 S is singular, the sources are orthogonal to that level (A u = 0), and _shifted takes the
    value on the complement. Returns per channel (functions, value, |u^T source| for each exact level) and the T, W
    and T + W sums over the channels asked for."""
    sys.path.insert(0, HERE)
    sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import he_2p_channels as hc
    import he_2p_odd as odd
    import he_2p_sub as sub
    import he_2p_sub_even as ev
    import he_2p_t0 as t0
    import po
    from solver import Primitive
    from states import TripletState
    Q = flint.fmpq
    Z = Q(2)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    E0 = -Z * Z / 2 - Z * Z / 8
    sets = [(Z / 2, Z)]
    tch = t0.t_chan(omega, sets, steep=steep, others=others)
    ech = hc.chan_for(omega, sets, 0, steep=steep, others=others)
    st = TripletState("1s2p", "P", [f0], flint.fmpq_mat([[1]]), energy=E0, prec=prec)
    out = {}
    old = flint.ctx.prec
    for L in channels:
        t = time.time()
        integ = sub.Integrator()
        if L == "Po":
            basis = tch[L]
            H, S = po.build_matrices(basis, Z, sign=-1, lam=0)
            src, _ = sub.po_sigma_matrix(basis, [f0], E0, Z, 0, integ, prec)
            left = src
        elif L in ("Fo", "Do"):
            basis = tch[L]
            H, S = odd.fast_matrices(L, basis, Z, lam=0)
            src, _ = sub.sigma_matrix(L, basis, [f0], E0, Z, 0, integ, prec)
            left = src
        else:
            basis = ech[L]
            H, S = ev.lam_matrices(L, basis, Z, 0)
            left, src, _ = ev.eta_zeta(L, basis, [f0], E0, Z, 0, integ, prec)
        M, nulls = _shifted(H, S, E0)
        flint.ctx.prec = prec
        try:
            N = 6 * st.s
            Ma = flint.arb_mat(M)
            q = (left.transpose() * Ma.solve(src))[0, 0]
            if L in t0.TWEIGHTS:
                val = 3 * flint.arb(t0.TWEIGHTS[L]) * q / (10 * N)
            else:
                val = -flint.arb(hc.WEIGHTS[L]) * q / (5 * N)
            orth = [max(abs((flint.arb_mat(u).transpose() * v)[0, 0]) for v in (left, src)) for u in nulls]
            out[L] = dict(n=len(basis), value=val, orth=orth, seconds=round(time.time() - t, 1))
        finally:
            flint.ctx.prec = old
        if verbose:
            r = out[L]
            print(f"  1s2p, omega {omega}, steep {', '.join(steep) or 'none'} (others {', '.join(others)}), {L}: "
                  f"{r['n']} functions; plateau part {r['value'].str(12)}; exact levels {len(r['orth'])}, |u^T source| "
                  f"{', '.join(x.str(3) for x in r['orth']) or '-'} ({r['seconds']} s)", flush=True)
    flint.ctx.prec = prec
    try:
        tsum = sum((out[L]["value"] for L in ("Fo", "Do", "Po") if L in out), flint.arb(0))
        wsum = sum((out[L]["value"] for L in ("S", "Pe", "De") if L in out), flint.arb(0))
        total = tsum + wsum
        if verbose:
            head = f"  1s2p, omega {omega}, steep {', '.join(steep) or 'none'}: "
            if all(L in out for L in ("Fo", "Do", "Po", "S", "Pe", "De")):
                print(head + f"T = {tsum.str(12)}, W = {wsum.str(12)}, T + W = {total.str(12)}, T + W - 5/2 = "
                      f"{(total - flint.arb(5) / 2).str(5)}", flush=True)
            else:
                print(head + "channels " + ", ".join(out) + f" only: their sum {(tsum + wsum).str(12)}", flush=True)
    finally:
        flint.ctx.prec = old
    return out, tsum, wsum, total


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "exact":
        plateau_1s2p(int(a[1]), tuple(a[2:]))
        sys.exit(0)
    if a and a[0] == "readt":
        read_t(int(a[1]), int(a[2]), tuple(a[3].split(",")), tuple(a[4:]))
    elif a and a[0] == "readw":
        read_w(int(a[1]), int(a[2]), tuple(a[3].split(",")), tuple(a[4:]))
    else:
        main()
