"""W3c (blind checker), run 65: which split of section 30's constants the stored 2³P rows follow, and the next large-k terms
with Phi's own B3, C3 and D3 fixed (NOTES.md section 78). Run 65 was blind to the lead (section 0). Stored rows only
(he_2p_a3_fit.stored, sections 75 and 76): no new row, no integral over k, no QED number. Every number is an estimate.

The rows kR_N(k)/10 follow A3 + B3/sqrt k + C3 ln k/k + D3/k + (E ln k + F)/k^1.5 + ... up to the basis's reach.
he_2p_d3_own gives Phi's own B3 and D3 in two forms (section 77): per part (section 30's constants for the T and W parts,
CB_X P1_X + CB_Y P1_Y and kappa_X Lam_X + kappa_Y Lam_Y) and with one constant ((5 sqrt2/7)(P1_X + P1_Y) and
kappa (Lam_X + Lam_Y)); C3 is the same in both. On a finite Phi the two differ (the T/W ratios of P1 and Lam are not
exactly 6 and 4), so the rows can tell them apart:

  `steps`:      Phi's own constants at every omega of he_2p_d3_own.json, their steps between sizes, and B3 against
                appendix C's -2 B2 and the shortcut -2 B2 (1 + rho).
  `windows`:    B3 and C3 of one form fixed, A3, D3, E, F solved on he_pl3_tail's 4-node windows (he_pl3_tail.fit); a
                form the rows follow makes D3 settle on that form's own D3 at large k. The error of the wrong B3 enters
                D3 as about dB3 sqrt(k), so it grows along the windows.
  `b3_windows`: C3 and D3 of one form fixed, A3, B3, E, F solved on the same windows: B3 read window by window, against
                the two forms' B3 (they differ by 4.3e-5 relative on omega 4).
  `aef`:        B3, C3 and D3 of the per-part form fixed, A3, E, F solved on 3-node windows: the next terms, for the
                tail beyond the rule's cutoff.

Run:  python helium/checks/w3c/he_2p_d3_split.py        (output he_2p_d3_split_output.txt)
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_2p_a3_fit as af  # noqa: E402
import he_pl3_tail as tail  # noqa: E402

JSON = os.path.join(HERE, "he_2p_d3_own.json")
OUT = os.path.join(HERE, "he_2p_d3_split_output.txt")
FORMS = {"per part": ("B3 per part", "D3 per part"), "one constant": ("B3 one constant", "D3 one kappa")}
NAMES = {af.R2: "R2", af.HALF: "HALF", af.R4: "R4"}


def own(omega, form):
    o = json.load(open(JSON, encoding="utf-8"))[str(omega)]
    b, d = FORMS[form]
    return {"A3": mp.mpf(o["A3"]), "B3": mp.mpf(o[b]), "C3": mp.mpf(o["C3"]), "D3": mp.mpf(o[d])}


def windows(rows, c):
    """[(window, A3, D3, E, F)] with c's B3 and C3 fixed, on every 4-node window the rows hold."""
    out = []
    for w in tail.WINDOWS:
        if all(k in rows for k in w):
            x = tail.fit(rows, w, c["B3"], c["C3"])
            out.append((w, x[0], x[1], x[2], x[3]))
    return out


def fit_aef(rows, win, B, C, D):
    """A3, E, F on three nodes with B3, C3 and D3 fixed."""
    funcs = [lambda k: mp.mpf(1), lambda k: mp.log(k) / k ** 1.5, lambda k: 1 / k ** 1.5]
    M = mp.matrix([[f(mp.mpf(k)) for f in funcs] for k in win])
    y = mp.matrix([rows[k] - B / mp.sqrt(k) - C * mp.log(k) / k - D / k for k in win])
    return mp.lu_solve(M, y)


def fit_b_cd(rows, win, C, D):
    """A3, B3, E, F on four nodes with C3 and D3 fixed: B3 window by window."""
    funcs = [lambda k: mp.mpf(1), lambda k: 1 / mp.sqrt(k), lambda k: mp.log(k) / k ** 1.5, lambda k: 1 / k ** 1.5]
    M = mp.matrix([[f(mp.mpf(k)) for f in funcs] for k in win])
    y = mp.matrix([rows[k] - C * mp.log(k) / k - D / k for k in win])
    return mp.lu_solve(M, y)


def b3_windows(rows, c):
    out = []
    for w in tail.WINDOWS:
        if all(k in rows for k in w):
            x = fit_b_cd(rows, w, c["C3"], c["D3"])
            out.append((w, x[0], x[1], x[2], x[3]))
    return out


SPARSE_WINDOWS = ([256, 1024, 4096, 16384], [1024, 4096, 16384, 65536])


def b3_sparse(st=None):
    """fit_b_cd (per-part C3 and D3 fixed) on four of the five k of W5 (steps of 4 in k), on every stored row set with
    Phi's own constants: [(omega, ladder, window, A3 - own A3, B3, B3/per part - 1, B3/one constant - 1)]. On omega 4 R2
    the same rows' dense windows give the answer, so the sparse fit's own bias there can be read off."""
    st = st if st is not None else af.stored()
    data = json.load(open(JSON, encoding="utf-8"))
    out = []
    for (om, lad), rw in sorted(st.items()):
        if lad not in NAMES or str(om) not in data:
            continue
        cp, co = own(om, "per part"), own(om, "one constant")
        for w in SPARSE_WINDOWS:
            if all(k in rw for k in w):
                x = fit_b_cd(rw, w, cp["C3"], cp["D3"])
                out.append((om, NAMES[lad], w, x[0] - cp["A3"], x[1], x[1] / cp["B3"] - 1, x[1] / co["B3"] - 1))
    return out


AEF_WINDOWS = [[256, 362, 512], [362, 512, 724], [512, 724, 1024], [724, 1024, 1448], [1024, 1448, 2048],
               [1448, 2048, 2896], [2048, 2896, 4096], [2896, 4096, 5793], [4096, 5793, 8192], [5793, 8192, 11585],
               [8192, 11585, 16384], [11585, 16384, 23170], [16384, 23170, 32768], [23170, 32768, 46341]]


def aef(rows, c):
    out = []
    for w in AEF_WINDOWS:
        if all(k in rows for k in w):
            x = fit_aef(rows, w, c["B3"], c["C3"], c["D3"])
            out.append((w, x[0], x[1], x[2]))
    return out


SHARED_JSON = os.path.join(HERE, "he_2p_own_d_shared.json")
STEP_KEYS = ("A3", "B3 per part", "C3", "D3 per part", "B3 one constant", "D3 one kappa")


def steps():
    """Phi's own constants at every stored omega (he_2p_d3_own.json), their steps from omega - 1 and the ratio of
    successive steps, and B3/(-2 B2) - 1 and B3/(-2 B2 (1 + rho)) - 1 with B2, rho of he_2p_own_d_shared.json."""
    data = json.load(open(JSON, encoding="utf-8"))
    sh = json.load(open(SHARED_JSON, encoding="utf-8"))
    oms = sorted(int(k) for k in data)
    lines = ["Phi's own constants (he_2p_d3_own.json, grid 0) by omega; step = value - value at omega - 1, q = step / previous step"]
    for k in STEP_KEYS:
        lines.append(f"  {k}:")
        prev, prev_step = None, None
        for om in oms:
            v = float(data[str(om)][k])
            s = v - prev if prev is not None else None
            q = s / prev_step if (s is not None and prev_step) else None
            lines.append(f"    omega {om}: {v:.10g}" + (f"   step {s:+.6g}" if s is not None else "")
                         + (f"   q {q:+.3f}" if q is not None else ""))
            prev, prev_step = v, s
    lines.append("  B3 per part against appendix C's -2 B2 (exact for an eigenstate) and the shortcut -2 B2 (1 + rho):")
    for om in oms:
        b3 = float(data[str(om)]["B3 per part"])
        b3o = float(data[str(om)]["B3 one constant"])
        B2, rho = float(sh[str(om)]["B2"]), float(sh[str(om)]["rho"])
        lines.append(f"    omega {om}: B3/(-2B2) - 1 {b3 / (-2 * B2) - 1:+.4e}   B3/(-2B2(1+rho)) - 1 "
                     f"{b3 / (-2 * B2 * (1 + rho)) - 1:+.4e}   one constant/(-2B2) - 1 {b3o / (-2 * B2) - 1:+.4e}   "
                     f"rho {rho:+.4e}   grid 1 - grid 0 (B3, rel.) {float(data[str(om)]['grid 1 B3 per part']) / b3 - 1:+.2e}"
                     f"   (D3) {float(data[str(om)]['grid 1 D3 per part']) - float(data[str(om)]['D3 per part']):+.2e}")
    return lines


def main(path=OUT):
    mp.mp.dps = 30
    st = af.stored()
    data = json.load(open(JSON, encoding="utf-8"))
    lines = ["# python helium/checks/w3c/he_2p_d3_split.py   (W3c run 65; stored rows only, no integral over k; estimates)"]
    lines += steps()
    res = {}
    for (om, lad), rw in sorted(st.items()):
        if lad not in (af.R2, af.HALF) or str(om) not in data:
            continue
        name = NAMES[lad]
        nk = len([k for k in rw if k != "A3N"])
        for form in FORMS:
            c = own(om, form)
            ws = windows(rw, c)
            if not ws:
                continue
            res[(om, name, form)] = ws
            lines.append(f"omega {om} {name} ({nk} k), {form}: B3 {mp.nstr(c['B3'], 12)}, C3 {mp.nstr(c['C3'], 12)} fixed; "
                         f"own D3 {mp.nstr(c['D3'], 10)}, own A3 {mp.nstr(c['A3'], 10)}, A3_N {mp.nstr(rw['A3N'], 10)}")
            for w, a, d, e, f in ws:
                lines.append(f"    window {str(w):30s} D3 - own {mp.nstr(d - c['D3'], 5):>10s}   A3 - own "
                             f"{mp.nstr(a - c['A3'], 4):>10s}   E {mp.nstr(e, 6):>10s}   F {mp.nstr(f, 6):>10s}")
        cp, co = own(om, "per part"), own(om, "one constant")
        for form, c in (("per part", cp), ("one constant", co)):
            bw = b3_windows(rw, c)
            if not bw:
                continue
            res[(om, name, "b3 " + form)] = bw
            lines.append(f"omega {om} {name}: C3 and D3 ({form}, {mp.nstr(c['D3'], 10)}) fixed; A3, B3, E, F on 4 nodes; "
                         f"B3 per part {mp.nstr(cp['B3'], 10)}, one constant {mp.nstr(co['B3'], 10)}")
            for w, a, b, e, f in bw:
                lines.append(f"    window {str(w):30s} B3 {mp.nstr(b, 10):>12s}   / per part - 1 "
                             f"{mp.nstr(b / cp['B3'] - 1, 3):>10s}   / one constant - 1 {mp.nstr(b / co['B3'] - 1, 3):>10s}")
        c = cp
        ae = aef(rw, c)
        if ae:
            res[(om, name, "aef")] = ae
            lines.append(f"omega {om} {name}: per-part B3, C3 and D3 fixed; A3, E, F on 3 nodes")
            for w, a, e, f in ae:
                lines.append(f"    window {str(w):22s} A3 - own {mp.nstr(a - c['A3'], 5):>11s}   E {mp.nstr(e, 6):>10s}   "
                             f"F {mp.nstr(f, 6):>10s}")
    lines.append("B3 on four of W5's five k (steps of 4 in k), per-part C3 and D3 fixed (b3_sparse):")
    for om, name, w, da, b, rp, ro in b3_sparse(st):
        lines.append(f"    omega {om} {name:4s} {str(w):26s} B3 {mp.nstr(b, 10):>12s}   / per part - 1 {mp.nstr(rp, 3):>10s}"
                     f"   / one constant - 1 {mp.nstr(ro, 3):>10s}   A3 - own {mp.nstr(da, 4)}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if path:
        open(path, "w", encoding="utf-8").write(text)
    return res


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else OUT)
