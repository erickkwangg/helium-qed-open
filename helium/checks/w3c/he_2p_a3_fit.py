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
      python helium/checks/w3c/he_2p_a3_fit.py density   (run 63: the density and omega steps and the B3 fits from
      the stored rows; section 76)
      python helium/checks/w3c/he_2p_a3_fit.py a3shift   (run 63: rule HE-E3's estimator against errors in A3 and B3)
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


R4 = tuple("5 10 40 160 640 2560 10240 40960".split())  # std5 + 10240 + 40960: ratio 4
R2 = tuple("5 10 20 40 80 160 320 640 1280 2560 5120 10240 20480 40960".split())  # r2b + 5120 ... 40960: ratio 2
HALF = tuple(sorted(R2 + tuple(str(15 * 2 ** j) for j in range(12)), key=int))  # + 15 2^j, 15 to 30720: ratio sqrt 2
OUT = os.path.join(HERE, "he_2p_a3_fit_output.txt")
SUB_ROWS_OUT = os.path.join(HERE, "he_2p_sub_rows_output.txt")
_HEADS = (r"== python he_2p_a3_fit\.py (\d+) ([\d ]+)$", r"== he_2p_a3_fit\.rows\((\d+), (?:half-like ladder )?([\d ]+), ks = ",
          r"== python he_2p_sub_rows\.py fastrows (\d+) ([\d ]+) \(fprec")


def stored(paths=(OUT, SUB_ROWS_OUT), rel=mp.mpf("1e-10")):
    """{(omega, ladder): {k: k R_N(k)/10, "A3N": A3_N}} (mpf) from this script's row blocks and he_2p_sub_rows' fastrows
    blocks (integer k > 0 only; run 63, NOTES.md section 76). Blocks of one (omega, ladder) are merged, and must agree to
    rel where both hold a value (the fast route is deterministic; the two files print 16 and 12 digits)."""
    import re
    out = {}
    for path in paths:
        key = None
        for line in open(path, encoding="utf-8"):
            if line.startswith("=="):
                ms = [re.match(h, line.rstrip()) for h in _HEADS]
                m = next((x for x in ms if x), None)
                key = (int(m.group(1)), tuple(m.group(2).split())) if m else None
                cur = {}
                continue
            if key is None:
                continue
            m = re.search(r"A3_N = \[(-?[\d.]+) \+/-", line)
            v = None
            if m and "A3N" not in cur:
                v = ("A3N", mp.mpf(m.group(1)))
            m = re.match(r"  k = (\d+): .*?k R_N/10 = \[?(-?[\d.]+(?:e-?\d+)?)", line)
            if m and int(m.group(1)) > 0:
                v = (int(m.group(1)), mp.mpf(m.group(2)))
            if v is None:
                continue
            cur[v[0]] = v[1]
            d = out.setdefault(key, {})
            if v[0] in d and abs(d[v[0]] - v[1]) > rel * abs(v[1]):
                raise ValueError(f"{key} {v[0]}: {d[v[0]]} and {v[1]} disagree")
            d.setdefault(v[0], v[1])
    return out


def density(st=None, show=True):
    """The ladder's density steps per omega (run 63, NOTES.md section 76), from stored rows only: R2 - R4 (the same reach,
    kappa to 40960; at omega 3, whose R4 rows at the integer k of the fits are missing, R4 + 163840 there, whose reach
    moves the rows at k <= 65536 by under 3e-5 and is marked "+"; A3_N always from R4 itself), HALF - R2, the ratio of
    each omega's R2 - R4 step to the previous omega's where both hold the k, and the omega steps on R2.
    Returns {"r2r4": {omega: {k: step}}, "halfr2": ..., "ratio": ..., "omega_r2": ...} (mpf)."""
    st = stored() if st is None else st
    R4b = R4 + ("163840",)
    res = dict(r2r4={}, mark={}, halfr2={}, ratio={}, omega_r2={})
    omegas = sorted({om for (om, lad) in st if lad == R2})
    for om in omegas:
        a, s = st[(om, R2)], {}
        for k in a:
            if (om, R4) in st and k in st[(om, R4)]:
                s[k] = a[k] - st[(om, R4)][k]
            elif k != "A3N" and (om, R4b) in st and k in st[(om, R4b)]:
                s[k] = a[k] - st[(om, R4b)][k]
                res["mark"][(om, k)] = "+"
        res["r2r4"][om] = s
        if (om, HALF) in st:
            res["halfr2"][om] = {k: st[(om, HALF)][k] - a[k] for k in st[(om, HALF)] if k in a}
        if om - 1 in res["r2r4"]:
            p = res["r2r4"][om - 1]
            res["ratio"][om] = {k: s[k] / p[k] for k in s if k in p}
            b = st[(om - 1, R2)]
            res["omega_r2"][om] = {k: a[k] - b[k] for k in a if k in b}
    if show:
        def line(name, d, om, fmt=5):
            ks = sorted((k for k in d if k != "A3N"), key=int) + (["A3N"] if "A3N" in d else [])
            cells = [f"{k}: {mp.nstr(d[k], fmt)}{res['mark'].get((om, k), '') if name.startswith('R2 - R4') else ''}"
                     for k in ks]
            print(f"  omega {om}  {name:24s} " + ";  ".join(cells))
        print("  density and omega steps of k R_N/10 (and A3_N) from stored rows ('+': R4 + 163840 for R4):")
        for om in omegas:
            line("R2 - R4", res["r2r4"][om], om)
            if om in res["ratio"]:
                line(f"ratio to omega {om - 1}", res["ratio"][om], om, 3)
            if om in res["halfr2"]:
                line("HALF - R2", res["halfr2"][om], om, 4)
            if om in res["omega_r2"]:
                line(f"R2: omega {om - 1} -> {om}", res["omega_r2"][om], om)
    return res


W5 = [256, 1024, 4096, 16384, 65536]  # the five k of the run 62 and 63 row jobs


def b3_free(st=None, show=True):
    """B3 fitted with only C3 fixed (he_pl3_tail.fit_b: A3, B3, D3, E, F solved on five nodes) on every stored (omega,
    ladder) that holds the five k of W5, against appendix C's printed B3 = -2 B_2 and Phi's own B3 (1 + rho) (run 63,
    NOTES.md section 76). On omega 3, where the rows hold 19 k, the five spread nodes give the same B3 as the windows
    of section 75 item 3 to 1e-4 relative. Returns {(omega, ladder): (B3 free, B3 free / printed - 1, / own - 1, A3)}."""
    st = stored() if st is None else st
    out = {}
    for (om, lad), rw in sorted(st.items()):
        if not all(k in rw for k in W5):
            continue
        c = constants(om)
        x = tail.fit_b(rw, W5, c["C3own"])
        out[(om, lad)] = (x[1], x[1] / c["B3"] - 1, x[1] / c["B3own"] - 1, x[0])
        if show:
            name = {R4: "R4", R2: "R2", HALF: "HALF"}.get(lad, " ".join(lad[-2:]))
            print(f"  omega {om} {name:16s} B3 free {mp.nstr(x[1], 10)}: / printed - 1 {mp.nstr(out[(om, lad)][1], 4)}, "
                  f"/ (1 + rho) printed - 1 {mp.nstr(out[(om, lad)][2], 4)} (rho {mp.nstr(c['rho'], 4)});  A3 "
                  f"{mp.nstr(x[0], 10)}, A3_N {mp.nstr(rw['A3N'], 10)}")
    return out


def a3_shift(deltas=("1e-2", "-1e-2", "1e-1", "-1e-1"), show=True):
    """How rule HE-E3's estimator (he_el3.estimate, NOTES.md section 31) answers an error in A3 (run 63, section 76).

    Rs = k R_N/10 - A3 - ...; Q0 and Q12 change by -dA times the panels' weight sums (1 and K - 1 to 1e-18), the fit's
    offset column k^1.5 takes -dA k^1.5 exactly (least squares reproduces any column of its design), so delta0 -> delta0
    - dA and E, G, H, I and T do not move, and I3 = Q0 + Q12 - delta0 (K - 1) + T moves by exactly -dA: the offset absorbs
    an A3 error except on [0, 1]. An error in B3 is not absorbed (-dB k in y is not a column). Shown on the stored 2³S
    rows o6w7 of rule HE-E3 with its own constants; only differences of I3 are printed, no value of E_L3 is formed.
    So for rule HE2P-E3 with this estimator, Phi's own A3 matters for the value only through dA itself; it matters for
    u_onset = 300 |delta0|, which an error dA inflates by 300 |dA|, and for a guard on delta0's sign."""
    import he_el3 as R
    _, rows, _ = R.load("densex_o6_w7")
    c = R.consts(7)
    base = R.estimate(rows, c)
    out = []
    for d in deltas:
        dA = mp.mpf(d)
        ca, cb = dict(c, A3=c["A3"] + dA), dict(c, B3=c["B3"] * (1 + dA / c["A3"]))
        ra, rb = R.estimate(rows, ca), R.estimate(rows, cb)
        out.append((dA, ra["I3"] - base["I3"], ra["d0"] - base["d0"], ra["T"] - base["T"], rb["I3"] - base["I3"]))
        if show:
            print(f"  dA {mp.nstr(dA, 3):>6s}: I3 shift + dA {mp.nstr(out[-1][1] + dA, 3)};  delta0 shift + dA "
                  f"{mp.nstr(out[-1][2] + dA, 3)};  T shift {mp.nstr(out[-1][3], 3)};  B3 times (1 + dA/A3): I3 shift "
                  f"{mp.nstr(out[-1][4], 6)}")
    return out


def bcd_slopes(show=True):
    """dI3/dB3, dI3/dC3 and dI3/dD3 of rule HE-E3's estimator on its stored 2³S rows o6w7 (run 63, after the first push;
    NOTES.md section 76 item 6): I3 is linear in each constant (Q0, Q12 and the least-squares fit are linear in the
    rows less the subtracted terms), so one unit shift gives the slope; also the fit's rms with D3 + 1, which guard g2
    (rms < 1) sees. Only differences of I3 are printed."""
    import he_el3 as R
    _, rows, _ = R.load("densex_o6_w7")
    c = R.consts(7)
    base = R.estimate(rows, c)
    out = {}
    for name in ("B3", "C3", "D3"):
        r = R.estimate(rows, dict(c, **{name: c[name] + 1}))
        out[name] = (r["I3"] - base["I3"], r["rms"])
    if show:
        print("  per unit of each constant: " + ";  ".join(f"dI3/d{n} {mp.nstr(v[0], 6)}" for n, v in out.items())
              + f";  fit rms {mp.nstr(base['rms'], 3)} -> {mp.nstr(out['D3'][1], 3)} with D3 + 1")
    return out, base["rms"]


def main(argv):
    if argv and argv[0] == "a3shift":
        mp.mp.dps = 40
        print("== python he_2p_a3_fit.py a3shift", flush=True)
        a3_shift()
        bcd_slopes()
        return
    if argv and argv[0] == "density":
        mp.mp.dps = 40
        print("== python he_2p_a3_fit.py density", flush=True)
        st = stored()
        density(st)
        print("  B3 free on the five k of W5 (A3, B3, D3, E, F solved; C3 of Phi fixed):")
        b3_free(st)
        return
    omega, steep = int(argv[0]), tuple(argv[1:])
    mp.mp.dps = 40
    print(f"== python he_2p_a3_fit.py {' '.join(argv)}", flush=True)
    c = constants(omega)
    rw, A3N = rows(omega, steep)
    mp.mp.dps = 40
    fits(rw, c, A3N)


if __name__ == "__main__":
    main(sys.argv[1:])
