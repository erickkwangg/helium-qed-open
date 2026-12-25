"""W3c (blind checker), run 52: steep functions in the odd (T) and even (W) channels of P_L3 for the shared 2³P states, read
against YPP18 appendix C's G3 and F3 (NOTES.md section 65). Trials outside any rule: no integral over k, no QED number.

Run 51 (section 64) found the bases' own large-k constants of k P_L3 short of appendix C's: G3_N - G3 = 7.8e-4 and
F3 - F3_N = 0.127 at omega 5, both shrinking slowly with the basis, as for 2³S before steep functions were added
(section 26). Here each channel also gets steep pairs (kappa, o), o in (3/5, 2), kappa on a ladder (he_2p_t0.t_chan and
he_2p_channels.chan_for with steep = ladder; total degree <= omega - 1, the steep electron's powers a <= 1, c <= 1; ³Pᵒ
also in the order (o, kappa) with b <= 1, ³Dᵉ also kind 1 in the order (o, kappa)).

Printed per (omega, ladder), all on the same shared state Phi (states.solve_state):
  sizes of the six channels and the build time;
  guards of the steep build, exact for any Phi on bases that hold the length functions (they still do: supersets):
    (T0) sum_L (1/2) w_L b^T S^-1 l / N = -(5/6) <r1^2 + r2^2>   (he_2p_t0; T+ weights 3/5, 2/3, 1 on ³Pᵒ, ³Dᵒ, ³Fᵒ),
    (IW) sum_L W_L b_w^T S^-1 l / N = -(5/2) <r1^2 + r2^2>        (he_2p_w; W weights 1/3, 1/2, 1/4 on ³S, ³Pᵉ, ³Dᵉ),
    (I2) sum_L W_L b^T S^-1 l / N = -3                          (he_2p_channels; P weights of P_L2 on the same bases);
  the ³Pᵒ channel's own level (k_p, A_p) and check (a) of the deflation at k = 1;
  the bases' constants per channel: w_L b^T S^-1 b / N (||T||^2_N's parts) and W_L b_w^T S^-1 b / N (<W.P>_N's parts),
  G3_N = -(3/10) ||T||^2_N - 1/2 + (1/5) <W.P>_N and F3_N = -(3/10) <T(E - H)T>_N + (1/5) <W(E - H)P>_N, against
  appendix C's G3 (he_2p_g3.shared_state_g3, exact matrix element) and F3 = E + 4<1/r1> - (6/5)<1/r> on the same Phi;
  optionally rows of k P_L3 at large k and their rest k P_L3 - G3_N k^2 - F3_N k.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pl3_steep.py OMEGA LADDER [LADDER_W] [rows]
      LADDER (odd channels) and LADDER_W (even channels, default LADDER) are names in LADDERS (none, std, r2, half,
      and r2b and std5, which add a rung at 5 to r2 and std: the ladders above start at 10, four times the state's
      largest exponent 5/2, and that gap limits G3_N and F3_N most; section 65)
      python helium/checks/w3c/he_2p_pl3_steep.py summary [OUTPUT]   (section 65's table from the stored output)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import he_2p_channels as hc  # noqa: E402
import he_2p_pl3 as pl3  # noqa: E402
import he_2p_t0 as t0  # noqa: E402
import he_2p_w as hw  # noqa: E402

LADDERS = {"none": (),
           "std": ("10", "40", "160", "640", "2560"),                                   # R3c's lk_he.STEEP (ratio 4)
           "r2": ("10", "20", "40", "80", "160", "320", "640", "1280", "2560"),         # rule HE2P-E2's r2 (ratio 2)
           "half": ("10", "15", "20", "30", "40", "60", "80", "120", "160", "240", "320", "480", "640", "960", "1280",
                    "1920", "2560"),                                                   # rule HE2P-E2's half
           "r2b": ("5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560"),   # r2 with a rung at 5 (run 52)
           "std5": ("5", "10", "40", "160", "640", "2560"),                            # std with a rung at 5 (run 52)
           "r2c": ("7/2", "5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560"),  # r2b and a rung at 7/2
           "r2d": ("5", "7", "10", "20", "40", "80", "160", "320", "640", "1280", "2560")}    # r2b and a rung at 7
ROW_KS = ("1000", "10000", "100000")


def even_length_sources(p, steep):
    """{L: l} the even channels' length sources on p's W bases (he_2p_channels.source_matrix 'len'), as arb vectors."""
    from states import STATE_SETUPS
    chan = hc.chan_for(p.omega, STATE_SETUPS["2^3P"]["sets"], steep=steep)
    out = {}
    with p.tc._ctx():
        xa = flint.arb_mat([[v] for v in p.tc.st.x])
        for L, basis in chan.items():
            if len(basis) != p.wc.ch.data[L]["n"]:
                raise AssertionError("even channel bases differ")
            out[L] = flint.arb_mat(hc.source_matrix(L, basis, p.tc.st.basis, "len")) * xa
    return out


def guards(p, steep_w):
    """(T0), (IW), (I2) on p's bases: each (value, target)."""
    t0v, t0t = p.tc.r2_identity()
    ls = even_length_sources(p, steep_w)
    with p.tc._ctx():
        xa = flint.arb_mat([[v] for v in p.tc.st.x])
        r2 = (xa.transpose() * flint.arb_mat(hw.r2sum_matrix(p.tc.st.basis)) * xa)[0, 0] / p.N
        iw, i2 = flint.arb(0), flint.arb(0)
        for L, d in p.wc.ch.data.items():
            y = d["S"].solve(ls[L])
            iw += hw.WEIGHTS[L] * (d["bw"].transpose() * y)[0, 0] / p.N
            i2 += hc.WEIGHTS[L] * (d["b"].transpose() * y)[0, 0] / p.N
        return dict(T0=(t0v, t0t), IW=(iw, -5 * r2 / 2), I2=(i2, flint.arb(-3)))


def channel_parts(p):
    """Per channel: T: w_L b^T S^-1 b / N and w_L y^T (E S - H) y / N; W: W_L b_w^T S^-1 b / N and its (E - H) pairing."""
    out = {}
    with p.tc._ctx():
        for L, d in p.tc.data.items():
            y = d["S"].solve(d["b"])
            out[L] = (t0.TWEIGHTS[L] * (d["b"].transpose() * y)[0, 0] / p.N,
                      t0.TWEIGHTS[L] * (y.transpose() * (p.E * d["S"] - d["H"]) * y)[0, 0] / p.N)
        for L, d in p.wc.ch.data.items():
            yv, yw = d["S"].solve(d["b"]), d["S"].solve(d["bw"])
            out[L] = (hw.WEIGHTS[L] * (d["bw"].transpose() * yv)[0, 0] / p.N,
                      hw.WEIGHTS[L] * (yw.transpose() * (p.E * d["S"] - d["H"]) * yv)[0, 0] / p.N)
    return out


def trial(omega, ladder, ladder_w=None, rows=False, prec=384, g3=None):
    import he_2p_g3
    ladder_w = ladder if ladder_w is None else ladder_w
    steep, steep_w = LADDERS[ladder], LADDERS[ladder_w]
    t = time.time()
    p = pl3.PL3(omega, prec=prec, steep=steep, steep_w=steep_w)
    p.omega = omega
    tb = time.time() - t
    sizes = dict(p.tc.sizes)
    sizes.update({L: d["n"] for L, d in p.wc.ch.data.items()})
    out = dict(omega=omega, ladder=ladder, ladder_w=ladder_w, sizes=sizes, build=tb, kp=p.tc.kp, Ap=p.tc.Ap,
               k0=p.wc.k0, Aw=p.wc.Aw)
    t = time.time()
    out["guards"] = guards(p, steep_w)
    with p.tc._ctx():
        k1 = flint.arb(1)
        pole, smooth = p.tc.total(k1)
        plain = sum((p.tc.plain(L, k1) for L in p.tc.data), flint.arb(0))
        out["defl_a"] = (pole + smooth - plain) / plain
    out["parts"] = channel_parts(p)
    out["const"] = p.constants_N()
    out["F3_ypp"] = p.f3_ypp()
    out["G3_ypp"] = g3 if g3 is not None else he_2p_g3.shared_state_g3(omega, st=p.tc.st)["G3"]
    out["t_const"] = time.time() - t
    if rows:
        out["rows"] = {}
        for ks in ROW_KS:
            k = pl3.kval(ks)
            with p.tc._ctx():
                v = k * p.value(k)
                c = out["const"]
                out["rows"][ks] = (v, v - c["G3"] * k * k - c["F3"] * k)
    return p, out


def fmt(x, d=10):
    return x.str(d, radius=False) if hasattr(x, "str") else str(x)


def print_trial(o):
    s = o["sizes"]
    print(f"omega {o['omega']}, odd ladder {o['ladder']}, even ladder {o['ladder_w']}: sizes Po {s['Po']}, Do {s['Do']}, "
          f"Fo {s['Fo']}; S {s['S']}, Pe {s['Pe']}, De {s['De']}; build {o['build']:.1f} s", flush=True)
    for nm, (v, tg) in o["guards"].items():
        print(f"  ({nm}) {fmt(v, 15)} against {fmt(tg, 15)}: difference {(v - tg).str(3)}")
    print(f"  ³Pᵒ own level: k_p = {fmt(o['kp'], 6)}, A_p = {fmt(o['Ap'], 6)}, A_p/k_p = {fmt(o['Ap'] / o['kp'], 6)}; "
          f"(a) at k = 1, (deflated - plain)/plain = {o['defl_a'].str(3)}; 2³S pole of W: k0 {fmt(o['k0'], 12)}, "
          f"A_w {fmt(o['Aw'], 12)}")
    pr = o["parts"]
    print("  per channel (b^T S^-1 b part, (E - H) part): " + "; ".join(f"{L} ({fmt(pr[L][0], 10)}, {fmt(pr[L][1], 10)})"
                                                                         for L in ("Po", "Do", "Fo", "S", "Pe", "De")))
    c = o["const"]
    g3, f3 = o["G3_ypp"], o["F3_ypp"]
    print(f"  ||T||^2_N {fmt(c['T2'], 12)}, <W.P>_N {fmt(c['WP'], 12)}, <T(E-H)T>_N {fmt(c['TH'], 12)}, "
          f"<W(E-H)P>_N {fmt(c['WH'], 12)}")
    print(f"  G3_N {fmt(c['G3'], 12)}, appendix C G3 {fmt(g3, 12)}, G3_N - G3 {(c['G3'] - g3).str(4, radius=False)}; "
          f"F3_N {fmt(c['F3'], 12)}, appendix C F3 {fmt(f3, 12)}, F3 - F3_N {(f3 - c['F3']).str(4, radius=False)}  "
          f"({o['t_const']:.1f} s)", flush=True)
    for ks, (v, rest) in o.get("rows", {}).items():
        print(f"    k {ks:>6}: k P_L3 = {fmt(v, 14)}, k P_L3 - G3_N k^2 - F3_N k = {fmt(rest, 8)}")


def _f3(x):
    return f"{x:+.4f}" if abs(x) >= 1e-3 else f"{x:+.2e}"


def summary(path=os.path.join(HERE, "he_2p_pl3_steep_output.txt")):
    """The table of NOTES.md section 65 from the stored output (its printed digits): per trial G3_N - G3 and F3_N - F3
    against appendix C, the T and W parts of ||T||^2_N and <W.P>_N, and the rows' rest against appendix C's constants,
    k P_L3 - G3 k^2 - F3 k = (k P_L3 - G3_N k^2 - F3_N k) + (G3_N - G3) k^2 + (F3_N - F3) k (an estimate from printed
    values)."""
    import re
    rows, cur = [], None
    num = r"(-?[0-9.]+(?:e-?[0-9]+)?)"
    for line in open(path, encoding="utf-8"):
        m = re.match(r"omega (\d+), odd ladder (\w+), even ladder (\w+): sizes Po (\d+), Do (\d+), Fo (\d+); S (\d+), Pe "
                     r"(\d+), De (\d+)", line)
        if m:
            cur = dict(omega=int(m.group(1)), ladder=m.group(2), ladder_w=m.group(3),
                       n_odd=sum(int(m.group(i)) for i in (4, 5, 6)), n_even=sum(int(m.group(i)) for i in (7, 8, 9)),
                       rows={})
            rows.append(cur)
            continue
        m = re.search(r"\|\|T\|\|\^2_N " + num + r", <W.P>_N " + num, line)
        if m and cur is not None:
            cur["T2"], cur["WP"] = float(m.group(1)), float(m.group(2))
        m = re.search(r"G3_N " + num + r", appendix C G3 " + num + r", .*F3_N " + num + r", appendix C F3 " + num, line)
        if m and cur is not None:
            cur["G3N"], cur["G3"], cur["F3N"], cur["F3"] = (float(m.group(i)) for i in (1, 2, 3, 4))
        m = re.match(r"\s+k\s+(\d+): k P_L3 = " + num + r", k P_L3 - G3_N k\^2 - F3_N k = " + num, line)
        if m and cur is not None:
            cur["rows"][int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    print("| omega | ladder (odd/even) | n odd | n even | ||T||^2_N | <W.P>_N | G3_N - G3 | F3_N - F3 | rest at 1e3 | "
          "1e4 | 1e5 |")
    for r in rows:
        rest = {k: v[1] + (r["G3N"] - r["G3"]) * k * k + (r["F3N"] - r["F3"]) * k for k, v in r["rows"].items()}
        print(f"| {r['omega']} | {r['ladder']}/{r['ladder_w']} | {r['n_odd']} | {r['n_even']} | {r['T2']:.9f} | "
              f"{r['WP']:.9f} | {r['G3N'] - r['G3']:.3e} | {_f3(r['F3N'] - r['F3'])} | "
              + " | ".join(f"{rest[k]:.1f}" for k in sorted(rest)) + " |")
    return rows


def main(argv):
    if argv and argv[0] == "summary":
        summary(*argv[1:2])
        return
    omega, ladder = int(argv[0]), argv[1]
    ladder_w = argv[2] if len(argv) > 2 and argv[2] != "rows" else None
    _, o = trial(omega, ladder, ladder_w, rows="rows" in argv)
    print_trial(o)


if __name__ == "__main__":
    main(sys.argv[1:])
