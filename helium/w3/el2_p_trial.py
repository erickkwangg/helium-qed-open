#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P, E_L2), run 12: first trial rows of P_L2(k) of the 2^3P state from the three
families of pfam.py. **Diagnostics, estimates: no rule, no value of E_L2, nothing compared with a published
number.** The point is to see the whole chain run and to test it on sum rules.

    python helium/w3/el2_p_trial.py --omega-s 6 --omega 4 --rungs 5 10 20 40 80 160 --out helium/w3/el2_p_trial_rows/T1.json

Families (a first guess, to be studied before any rule; NOTES.md section 20): bulk sets on the exponent pairs
of the 2^3P state, (3/5, 2) and (5/2, 5/2), to `--omega` (the 3S^e sets to omega + 1); and for each steep
exponent kappa of `--rungs`, with a <= 1 on the steep electron and a + b + c <= omega - 1:
  3S^e:  (kappa, 3/5) with c <= 2 (the product of two p waves coupled to S is r1.r2 = (r1^2 + r2^2 - r^2)/2,
         which needs r^2), and (kappa, 2) with c <= 1 (the outer electron kicked into an s wave);
  3P^e:  (kappa, 3/5) with c <= 1;
  3D^e:  kind '12' on (kappa, 3/5) and kind '11' on (kappa, 2), each with c <= 1.
The reasoning: at high k the kicked electron is near the nucleus. Kicking the inner 1s electron leaves the
outer 2p electron (exponent 3/5) with it in a p wave: the tensor r2_i r1_m, which has all three parts.
Kicking the outer electron from its p wave gives s and d waves beside the 1s electron (exponent 2).

What is printed and stored: the sum rules of the exact dipole vector b (Thomas-Reiche-Kuhn, the closure
against the direct <P^2> by channel, sum w omega against Z Q1 = 2 pi Z <delta(r1) + delta(r2)>), the
quadrature b against the exact b (checks 1 and 2 of el2_pl2.py), the closure of a.b against this state's own
A_2 by quadrature (el2_p_a2.row_p), k P_L2(k) on a short grid, and k P_L2 minus the large-k form with our
own four constants of 2^3P (A_2: rule A2P; B_2, C_2, D_2: rule D2), which must become small at large k.
(The first two rows of run 12, S6_O4_r6.json and S6_O4_r11.json, were made before the exact b existed, with
the quadrature b throughout; S6_O4_r11_xb.json is the second of them again with the exact b.)
"""
import argparse
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_helium as el2  # noqa: E402
import el2_p_a2  # noqa: E402
import el2_pl2  # noqa: E402
import pfam  # noqa: E402
from states import solve_state  # noqa: E402

KGRID = [0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4]
Z = 2


def families(omega, rungs, bulk=(("3/5", "2"), ("5/2", "5/2")), cross=False):
    """cross (an exploratory direction): also the steep functions with the other spectator, i.e. 3S^e and
    3P^e on (kappa, 2) with the powers of the (kappa, 3/5) sets, kind '12' on (kappa, 2), kind '11' on
    (kappa, 3/5)."""
    fs = pfam.family_set
    S, Pe, D = [], [], []
    for al, be in bulk:
        S += fs("S", omega + 1, al, be)
        Pe += fs("Pe", omega, al, be)
        D += fs("D", omega, al, be, "12")
        D += fs("D", omega, al, be, "11")
        if al != be:
            D += fs("D", omega, be, al, "11")
    for kap in rungs:
        S += [(k, f) for k, f in fs("S", omega - 1, kap, "3/5") if f.a <= 1 and f.c <= 2]
        S += [(k, f) for k, f in fs("S", omega - 1, kap, "2") if f.a <= 1 and f.c <= 1]
        Pe += [(k, f) for k, f in fs("Pe", omega - 1, kap, "3/5") if f.a <= 1 and f.c <= 1]
        D += [(k, f) for k, f in fs("D", omega - 1, kap, "3/5", "12") if f.a <= 1 and f.c <= 1]
        D += [(k, f) for k, f in fs("D", omega - 1, kap, "2", "11") if f.a <= 1 and f.c <= 1]
        if cross:
            S += [(k, f) for k, f in fs("S", omega - 1, kap, "2") if f.a <= 1 and f.c == 2]
            Pe += [(k, f) for k, f in fs("Pe", omega - 1, kap, "2") if f.a <= 1 and f.c <= 1]
            D += [(k, f) for k, f in fs("D", omega - 1, kap, "2", "12") if f.a <= 1 and f.c <= 1]
            D += [(k, f) for k, f in fs("D", omega - 1, kap, "3/5", "11") if f.a <= 1 and f.c <= 1]
    return {"S": S, "Pe": Pe, "D": D}


def constants():
    """Our large-k constants of P_L2 for 2^3P: A_2 of rule A2P (run 12), B_2, C_2, D_2 of rule D2 (run 2)."""
    a2 = json.loads((HERE / "el2_a2_g3_23P.json").read_text())["rules"]["A2"]["value"]
    d2 = json.loads((HERE / "el2_d2_23P.json").read_text())
    return {"A2": a2, "B2": d2["B2"]["value"], "C2": d2["C2"]["value"], "D2": d2["D2"]["value"]}


def table(files, out=None):
    """The stored trial rows side by side: sizes, sum rules, k P_L2 on the grid, and the change of k P_L2
    from the first row (convergence data; no value)."""
    rows = [(pathlib.Path(f).stem, json.loads(pathlib.Path(f).read_text())) for f in files]
    L = ["W3 run 12: trial rows of P_L2(k) of 2^3P (el2_p_trial.py; diagnostics, estimates; no rule, no value of E_L2,",
         "no F(K), nothing compared with a published number). b is the exact dipole vector unless the row says otherwise.", ""]
    for name, r in rows:
        fam = r["families"]
        L.append(f"{name}: state Omega = {r['omega_s']} (N = {r['N_state']}), bulk Omega = {r['omega']}, {len(r['rungs'])} rungs to "
                 f"{r['rungs'][-1]}, cross = {r.get('cross', False)}; N = " + " + ".join(str(fam[k]["N"]) for k in fam))
        L.append(f"   Thomas-Reiche-Kuhn {r['trk']:.8f};  sum w {r['sum_w']:.7f} of {r['channel_norms']['P2']:.7f};  sum w omega "
                 f"{r['sum_w_omega']:.5f} of Z Q1 {r['Z_Q1']:.5f};  closure of a.b {r['closure_ab']:.6f} of own A_2 {r['A2_own']:.6f}")
        if "check1_b_quadrature_error" in fam["S"]:
            L.append("   b by quadrature against the exact b: " + ", ".join(f"{fam[k]['check1_b_quadrature_error']:.1e}" for k in fam)
                     + ";  shares of sum w omega: " + " : ".join(f"{fam[k]['sum_w_omega'] / fam['S']['sum_w_omega']:.3f}" for k in fam))
        else:
            L.append("   (made with the quadrature b, before the exact b existed)")
    ks = rows[0][1]["kgrid"]
    L += ["", "k P_L2(k)", "%-24s" % "row" + "".join("%12g" % k for k in ks)]
    for name, r in rows:
        L.append("%-24s" % name + "".join("%12.6f" % v for v in r["k_PL2"]))
    L += ["", f"change of k P_L2(k) from the row {rows[0][0]}", "%-24s" % "row" + "".join("%12g" % k for k in ks)]
    base = np.array(rows[0][1]["k_PL2"])
    for name, r in rows[1:]:
        L.append("%-24s" % name + "".join("%12.2e" % v for v in (np.array(r["k_PL2"]) - base)))
    L += ["", "k P_L2 minus [A_2 + B_2/sqrt k + C_2 ln k/k + D_2/k] with our constants of 2^3P (rows that stored it)",
          "%-24s" % "row" + "".join("%12g" % k for k in ks)]
    for name, r in rows:
        if "k_PL2_minus_large_k_form" in r:
            L.append("%-24s" % name + "".join("%12.5f" % v for v in r["k_PL2_minus_large_k_form"]))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", nargs="+", help="stored rows: print them side by side (and write --out)")
    ap.add_argument("--omega-s", type=int, default=6, help="Omega of the 2^3P state")
    ap.add_argument("--omega", type=int, default=4)
    ap.add_argument("--rungs", nargs="*", default=["5", "10", "20", "40", "80", "160"])
    ap.add_argument("--order", type=int, default=8)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--cross", action="store_true", help="steep functions with the other spectator too (exploratory)")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.table:
        table(args.table, args.out)
        return
    t0 = time.time()
    st = solve_state("2^3P", args.omega_s)
    s = float(st.s.mid())
    bases = families(args.omega, args.rungs, cross=args.cross)
    radii = el2_pl2.steep_radii(args.rungs + ["2"]) if args.rungs else []
    rule = el2.steep_rule(args.order, radii)
    own = el2_p_a2.row_p(st, args.order)                 # this state's own A_2, <T>, norm on the plain rule
    norms = pfam.channel_norms(st, rule)
    row = {"label": "trial row (diagnostics, estimates); no value of E_L2", "omega_s": args.omega_s, "N_state": len(st.basis),
           "E": float(st.energy.mid()), "s": s, "omega": args.omega, "rungs": args.rungs, "order": args.order,
           "cross": bool(args.cross),
           "points": int(rule[0].size), "A2_own": own["A2"], "channel_norms": {k: float(v) for k, v in norms.items()},
           "Z_Q1": Z * float(st.Q1().mid()), "families": {}}
    ks = np.array(KGRID)
    kp = np.zeros(ks.size)
    tot = {"trk": 0.0, "sum_w": 0.0, "sum_w_omega": 0.0, "closure_ab": 0.0}
    for fam, basis in bases.items():
        t1 = time.time()
        S, T, V, W = pfam.exact_components(fam, basis, workers=args.workers)
        t2 = time.time()
        vec = pfam.source_vectors(st, fam, basis, rule, workers=args.workers)
        t3 = time.time()
        bx = pfam.dipole_vector_exact(basis, st)
        bxf = np.array([float(v.mid()) for v in bx])
        t4 = time.time()
        omegas, (alpha, beta, beta_q), info = el2_pl2.spectrum(T - Z * V + W, S, st.energy,
                                                               [list(vec["a"]), bx, list(vec["b"])])
        c = pfam.FAMILIES[fam]["contraction"] * 3 * s
        w = beta**2 / c
        jq = np.sum(beta_q**2 / (omegas + ks[:, None]), axis=1) / np.sum(beta**2 / (omegas + ks[:, None]), axis=1) - 1
        part = {"N": len(basis), "lowest_omega": float(omegas.min()), "highest_omega": float(omegas.max()),
                "check1_b_quadrature_error": float(np.max(np.abs(vec["b"] - bxf)) / np.max(np.abs(bxf))),
                "check2_J_quadrature_b_relative": float(np.max(np.abs(jq))),
                "closure_ab_quadrature_b": -float(np.sum(alpha * beta_q)) / c, "seconds_exact_b": t4 - t3,
                "orthonormality": info["orthonormality"], "sum_w": float(np.sum(w)),
                "trk": (2 / 3) * float(np.sum(w / omegas)), "sum_w_omega": float(np.sum(w * omegas)),
                "closure_ab": -float(np.sum(alpha * beta)) / c,
                "seconds": {"matrices": t2 - t1, "vectors": t3 - t2, "spectrum": time.time() - t3},
                "omegas": [float(x) for x in omegas], "alpha": [float(x) for x in alpha], "beta": [float(x) for x in beta]}
        for key in tot:
            tot[key] += part[key]
        kp += -ks * np.sum(alpha * beta / (omegas + ks[:, None]), axis=1) / c
        row["families"][fam] = part
        print(f"{fam}: N = {part['N']}, omega from {part['lowest_omega']:+.6f} to {part['highest_omega']:.3e}, "
              f"orthonormality {part['orthonormality']:.1e}; sum w {part['sum_w']:.6f} of {norms[fam]:.6f}; "
              f"b by quadrature against the exact b {part['check1_b_quadrature_error']:.1e}, J(k) with it "
              f"{part['check2_J_quadrature_b_relative']:.1e}; seconds {t2 - t1:.0f} + {t3 - t2:.0f} + {t4 - t3:.0f} + "
              f"{time.time() - t4:.0f}", flush=True)
    row.update(tot)
    row["kgrid"], row["k_PL2"] = KGRID, [float(x) for x in kp]
    print(f"Thomas-Reiche-Kuhn {tot['trk']:.8f} (2);  sum w {tot['sum_w']:.6f} of <P^2> {norms['P2']:.6f};  "
          f"sum w omega {tot['sum_w_omega']:.5f} of Z Q1 {row['Z_Q1']:.5f}")
    print(f"closure of a.b {tot['closure_ab']:.6f}; this state's own A_2 {own['A2']:.6f}  "
          f"(guards of that row: norm {own['norm_rel']:.1e}, <T> {own['T_minus_exact']:.1e})")
    print("k:        " + "".join("%11g" % k for k in KGRID))
    print("k P_L2(k):" + "".join("%11.5f" % v for v in kp))
    cst = constants()
    row["constants"] = cst
    big = ks >= 10
    form = cst["A2"] + cst["B2"] / np.sqrt(ks) + cst["C2"] * np.log(ks) / ks + cst["D2"] / ks
    row["k_PL2_minus_large_k_form"] = [float(x) for x in (kp - form)]
    print("k P_L2 minus [A_2 + B_2/sqrt k + C_2 ln k/k + D_2/k] with our constants of 2^3P (k >= 10):")
    print("          " + "".join("%11.5f" % v for v in (kp - form)[big]))
    print(f"total {time.time() - t0:.0f} s")
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")


if __name__ == "__main__":
    main()
