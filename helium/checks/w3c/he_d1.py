"""W3c run 30: appendix A's printed D1 of P_L1 on psi for helium 2³S, term by term, under the readings of NOTES.md
section 12, to set against the D1 that the P_L1 rows imply (section 40: about -131 to -137 on psi = S(7)). Blind to the
lead (NOTES.md section 0). No integral over k and no value of E_L1 is formed here.

Source: YPP18 (arXiv:1808.00806v3, e-print file bethe_rel_v4.tex), appendix A (`sec:app1`), the final D1 after `A11`
(source lines 735 to 754 of the v3 file) and the definitions after it (lines 755 to 766):

    D1 = -2 Z < H_A (E - H)'^-1 (r1/r1^3 . grad1 + r2/r2^3 . grad2) > + E4 (<2/r> - 4 E)
         + < (Z/2) p1 pi d3(r1) p1 + (Z/r1)(E - V)^2 - X1/2 - (1/2) p1^2 (Z/r1) p2^2
             + p1^i (Z/r1)(d^ij/r + r^i r^j/r^3) p2^j
             + [E - (Z + 1)/r2 + p2^2/2 + <1/r> + Z^2 (-7 + 9 ln 2)] pi Z d3(r1) + (1 <-> 2) >,
    X1 = (Z^2/r1^2)(E - V - p2^2/2) - (1/2) p1 (Z^2/r1^2) p1,
    <1/r1^3> = lim_a < theta(r1 - a)/r1^3 + 4 pi d3(r1)(gamma + ln a) >   (the Z^3/r1^3 inside (Z/r1)(E - V)^2).
The two averages with r1^-3, <r1^-3>_reg and <|grad1 psi|^2 r1^-2>, are he_d2's (radial route, he_d2_output.txt, runs 6
and 20); the other r1^-2 averages are recomputed here by the closed form and compared with he_d2's stored ones.

E4 = <H4> = <H_A> on the eigenstate (he_ea.py). For 2³S |psi|^2 is symmetric under exchange, so (1 <-> 2) doubles
every term; with p = -i grad and psi real,
    <p1^2 (Z/r1) p2^2> = Z Int lap1 psi r1^-1 lap2 psi,   <p1^i f B^ij p2^j> = Int grad1 psi . f B . grad2 psi,
and grad1 psi . B . grad2 psi has he_ea.b_entry's Breit form with phi = psi (u = psi_1/r1, w = psi_2/r2, Dl = r1^2 - r2^2):
    u w [(r1^2 + r2^2)/(2r) - 3r/4 + Dl^2/(4 r^3)] - u psi_r (Dl + r^2)/r^2 + psi_r w (Dl - r^2)/r^2 - 2 psi_r^2 / r.
The second-order term: with delta psi_A = sum c_i phi_i of he_ea's bordered solve on R3c's response family R(10; 8) + D5
(he_ea_rows/b_psi7_R10_8_D5.json, run 23) and he_ea.b_entry's K part kk_i = -(Z/4) <phi_i|(K1 + K2) psi> / pi^2
(K_a = r_a/r_a^3 . grad_a), it is -2 Z <delta psi_A|(K1 + K2) psi> / <psi|psi> = 8 sum_i c_i kk_i / N, N = <psi|psi>/pi^2.
For hydrogen 1s (delta phi_A = -(Z^2/2)(ln r - <ln r>) phi) the same term is 3 Z^6 (NOTES.md section 9).

The p1 pi d3(r1) p1 term (NOTES.md section 12): near r1 = 0, grad1 psi = r1-hat psi_1 - r2-hat psi_r + O(r1), so its
direction average is (Z/4) <4 pi d3(r1) (psi_1^2 + psi_r^2)> per electron pair after the doubling, with psi_1 and psi_r
at (0, r2, r2): he_d3.exact_terms' P1c and P1b. Readings: (a) total L = 0 between the p's: 0 on an S state; (b) l1 = 0,
the s-wave about the nucleus: (Z/4) P1b; no projection: (Z/4)(P1b + P1c). For one electron (section 9) only the
projected reading meets the rows.

The delta bracket, with d0 = <4 pi d3(r1)>, d1 = <4 pi d3(r1)/r2>, dp = <4 pi d3(r1) p2^2> (he_d2.delta_terms, exact):
    2 (Z/4) { [E + <1/r> + Z^2 (-7 + 9 ln 2)] d0 - (Z + 1) d1 + dp/2 }.

Integrals: he_pl2.integral (exact table, r2_exact, k3_exact) with he_pl3_sub.use_exact_rm2 (r1^-2 in closed form), he_pl2's
t quadrature for the rest (r1^-2 r^-2, r1^-2 Dl^2/r^3), he_d2.radial_I for the regularized r1^-3. Every number this file
prints is an estimate on a finite basis.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_d1.py OMEGA_PSI [OMEGA_PSI ...]   (first-order terms; the
      second-order term only where a stored b exists, he_ea_rows/b_psi{OMEGA}_R10_8_D5.json)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_d1.py series OMEGA_PSI   (the second-order term on he_ea's nested
      response series; the K part stored in he_ea_rows/kK_psi{OMEGA}_R10_8_D5.json)
"""
import json
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_d2  # noqa: E402
import he_d3  # noqa: E402
import he_ea  # noqa: E402
import he_pl2 as hp  # noqa: E402
import he_pl3_sub  # noqa: E402
from pe import mono  # noqa: E402

Q = flint.fmpq
Z = 2
HALF = Q(1, 2)


def integrate(f, e=0):
    """Int f [Dl^2 / r^3 if e == 2] d3r1 d3r2 / pi^2; r1^-3 monomials regularized as appendix A says (e = 0 only)."""
    tot = mp.mpf(0)
    for (fa, fb), m in f.items():
        A, B = str(fa), str(fb)
        for (p, q, s), v in m.items():
            if v == 0:
                continue
            if e == 2:
                val = hp.integral(p, q, s - 3, 2, A, B)
            elif p == -3:
                val = he_d2.radial_I(-3, q, s, A, B)
            else:
                val = hp.integral(p, q, s, 0, A, B)
            tot += hp._mpf(v) * val
    return tot


def first_order(omega_psi):
    """The first-order averages of D1 on psi = S(omega_psi), all over <psi|psi>."""
    mp.mp.dps = hp.DPS
    he_pl3_sub.use_exact_rm2()
    t0 = time.time()
    basis, xs, E = hp.solve_psi(omega_psi)
    psi, _, _, _ = hp.psi_functions(basis, xs)
    psi2 = he_d2.fprod(psi, psi)
    norm = integrate(psi2)
    out = {"omega_psi": omega_psi, "N_psi": len(basis), "E": E}

    def av(m):
        return integrate(hp.fmulmono(psi2, m)) / norm
    # (Z/r1)(E - V)^2 = Z [E^2/r1 + 2 E W/r1 + W^2/r1],  W = Z/r1 + Z/r2 - 1/r
    out["r1m1"] = av(mono(-1, 0, 0))
    out["rm1"] = av(mono(0, 0, -1))
    out["r1m2"] = av(mono(-2, 0, 0))
    out["r1m1_r2m1"] = av(mono(-1, -1, 0))
    out["r1m1_rm1"] = av(mono(-1, 0, -1))
    st = he_d3.stored_averages()[omega_psi]          # he_d2's radial route (runs 6 and 20), for the r1^-3 parts
    out["r1m3_reg"] = st["r1m3_reg"]
    out["r1m1_r2m2"] = av(mono(-1, -2, 0))
    out["r1m1_rm2"] = av(mono(-1, 0, -2))
    out["r1m2_r2m1"] = av(mono(-2, -1, 0))
    out["r1m2_rm1"] = av(mono(-2, 0, -1))
    out["r1m1_r2m1_rm1"] = av(mono(-1, -1, -1))
    t1 = time.time()
    # X1 (he_d2's form): Z^2 [E <r1^-2> + Z <r1^-3>_reg + Z <r1^-2 r2^-1> - <r1^-2 r^-1> - <|grad2|^2 r1^-2>/2
    #                          - <|grad1|^2 r1^-2>/2]
    out["g1_r1m2"] = st["g1_r1m2"]
    out["g2_r1m2"] = integrate(hp.fmulmono(he_d2.grad_sq(psi, 2), mono(-2, 0, 0))) / norm
    # cross-checks of the closed-form r1^-2 route against he_d2's radial route (stored, 15 digits)
    out["check_r1m2"] = [out[k] / st[k] - 1 for k in ("r1m2", "r1m2_r2m1", "r1m2_rm1", "g2_r1m2")]
    t2 = time.time()
    # <lap1 psi r1^-1 lap2 psi>
    l1, l2 = hp.clean(hp.lap1(psi)), hp.clean(he_ea.lap2(psi))
    out["lap1_r1m1_lap2"] = integrate(hp.fmulmono(he_d2.fprod(l1, l2), mono(-1, 0, 0))) / norm
    t3 = time.time()
    # <grad1 psi . r1^-1 B . grad2 psi>
    u = hp.clean(hp.fmulmono(hp.fd1(psi), mono(-1, 0, 0)))
    w = hp.clean(hp.fmulmono(hp.fd2(psi), mono(0, -1, 0)))
    pr = hp.clean(hp.fdr(psi))
    KA = {(1, 0, -1): HALF, (-1, 2, -1): HALF, (-1, 0, 1): Q(-3, 4)}       # r1^-1 [(r1^2 + r2^2)/(2r) - 3r/4]
    DLP = {(1, 0, -2): Q(1), (-1, 2, -2): Q(-1), (-1, 0, 0): Q(1)}         # r1^-1 (Dl + r^2)/r^2
    DLM = {(1, 0, -2): Q(1), (-1, 2, -2): Q(-1), (-1, 0, 0): Q(-1)}        # r1^-1 (Dl - r^2)/r^2
    uw = he_d2.fprod(u, w)
    tb = integrate(hp.fmulmono(uw, KA)) + integrate(hp.fmulmono(uw, mono(-1, 0, 0)), e=2) / 4
    tb += -integrate(hp.fmulmono(he_d2.fprod(u, pr), DLP)) + integrate(hp.fmulmono(he_d2.fprod(pr, w), DLM))
    tb += -2 * integrate(hp.fmulmono(he_d2.fprod(pr, pr), mono(-1, 0, -1)))
    out["grad1_r1m1_B_grad2"] = tb / norm
    t4 = time.time()
    ex = he_d3.exact_terms(omega_psi)[0]
    for k in ("d0", "d1", "dp", "P1b", "P1c"):
        out[k] = ex[k]
    out["seconds"] = [round(t1 - t0, 1), round(t2 - t1, 1), round(t3 - t2, 1), round(t4 - t3, 1)]
    return out


def second_order(omega_psi, mmax=10, deep=5):
    """-2 Z <delta psi_A|(K1 + K2) psi>/<psi|psi> on R(mmax; 8) + D(deep), with run 23's stored b, and E'_A there."""
    path = os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R{mmax}_8_D5.json")
    if not os.path.exists(path):
        return None
    mp.mp.dps = he_ea.DPS
    he_pl3_sub.use_exact_rm2()
    with open(path) as fh:
        d = json.load(fh)
    bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(d["keys"], d["b"])}
    ps = he_ea.PsiSide(omega_psi)
    ps.register()
    prims = he_ea.family(mmax, True, he_ea.DEEP[:deep])
    t0 = time.time()
    kk = []
    for prim in prims:
        phi = he_ea.basis_fn(prim)
        kk.append(-mp.mpf(Z) / 2 * (hp.fast_integral(phi, "ea_K") + he_ea.j_part(phi, ps) / 2))
    t1 = time.time()
    bs = he_ea.Bordered(prims, ps)
    ea, c = bs.solve([bmap[he_ea.key(f)] for f in prims])
    t2 = time.time()
    cm = [mp.mpf(ci.str(60, radius=False)) for ci in c]
    t1o = 8 * mp.fsum(ci * ki for ci, ki in zip(cm, kk)) / ps.norm
    ea_k = mp.fsum(ci * ki for ci, ki in zip(cm, kk)) / ps.norm       # the K part's share of E'_A
    return {"N_resp": len(prims), "EA": mp.mpf(ea.str(30, radius=False)), "EA_K_share": ea_k, "T1": t1o,
            "seconds": [round(t1 - t0, 1), round(t2 - t1, 1)]}


def second_order_series(omega_psi, mmax=10):
    """The K part kk on the union R(mmax; 8) + D5 (stored in he_ea_rows/), then T1 and E'_A on he_ea.response's nested
    series F(m; 8; D4), m = max(omega_psi, 6) .. mmax, and F(mmax; 8; Dk), k = 0 .. 5 (E'_A is a check: it must equal
    he_ea_output.txt's rows, made from the same stored b)."""
    path = os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R{mmax}_8_D5.json")
    kpath = os.path.join(HERE, "he_ea_rows", f"kK_psi{omega_psi}_R{mmax}_8_D5.json")
    mp.mp.dps = he_ea.DPS
    he_pl3_sub.use_exact_rm2()
    with open(path) as fh:
        d = json.load(fh)
    bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(d["keys"], d["b"])}
    ps = he_ea.PsiSide(omega_psi)
    union = he_ea.family(mmax, True, he_ea.DEEP)
    t0 = time.time()
    if os.path.exists(kpath):
        with open(kpath) as fh:
            dk = json.load(fh)
        kmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(dk["keys"], dk["kK"])}
    else:
        ps.register()
        kk = []
        for prim in union:
            phi = he_ea.basis_fn(prim)
            kk.append(-mp.mpf(Z) / 2 * (hp.fast_integral(phi, "ea_K") + he_ea.j_part(phi, ps) / 2))
        with open(kpath, "w") as fh:
            json.dump({"omega_psi": omega_psi, "what": "kK_i = -(Z/4) <phi_i|(K1 + K2) psi> / pi^2 (he_ea.b_entry's K part)",
                       "keys": [list(he_ea.key(f)) for f in union], "kK": [mp.nstr(v, he_ea.DPS) for v in kk],
                       "seconds": round(time.time() - t0)}, fh)
        kmap = {he_ea.key(f): v for f, v in zip(union, kk)}
    print(f"psi S({omega_psi}): union N {len(union)}, K part in {time.time() - t0:.0f} s", flush=True)
    res = {}

    def point(prims, label):
        t = time.time()
        bs = he_ea.Bordered(prims, ps)
        ea, c = bs.solve([bmap[he_ea.key(f)] for f in prims])
        cm = [mp.mpf(ci.str(60, radius=False)) for ci in c]
        t1o = 8 * mp.fsum(ci * kmap[he_ea.key(f)] for ci, f in zip(cm, prims)) / ps.norm
        res[label] = (len(prims), ea, t1o)
        print(f"  {label:14s} N {len(prims)}  E'_A {ea.str(12, radius=False)}  T1 {mp.nstr(t1o, 12)}  "
              f"({time.time() - t:.0f} s)", flush=True)
    for m in range(max(omega_psi, 6), mmax + 1):
        point(he_ea.family(m, True, he_ea.DEEP[:4]), f"F({m}; 8; D4)")
    for k in range(6):
        point(he_ea.family(mmax, True, he_ea.DEEP[:k]), f"F({mmax}; 8; D{k})")
    return res


def d1_parts(av, E4, T1=None):
    """Appendix A's D1 on psi, term by term (each with its (1 <-> 2) term), under the three readings."""
    E = av["E"]
    ln2 = mp.log(2)
    zm = mp.mpf(Z)
    E4term = E4 * (2 * av["rm1"] - 4 * E)
    W2 = (zm ** 2 * av["r1m3_reg"] + zm ** 2 * av["r1m1_r2m2"] + av["r1m1_rm2"] + 2 * zm ** 2 * av["r1m2_r2m1"]
          - 2 * zm * av["r1m2_rm1"] - 2 * zm * av["r1m1_r2m1_rm1"])
    EW = zm * av["r1m2"] + zm * av["r1m1_r2m1"] - av["r1m1_rm1"]
    ZEV2 = 2 * zm * (E ** 2 * av["r1m1"] + 2 * E * EW + W2)
    X1 = zm ** 2 * (E * av["r1m2"] + zm * av["r1m3_reg"] + zm * av["r1m2_r2m1"] - av["r1m2_rm1"]
                    - av["g2_r1m2"] / 2 - av["g1_r1m2"] / 2)
    mX1 = -X1                                          # -(1/2) X1 and -(1/2) X2
    p2p2 = -zm * av["lap1_r1m1_lap2"]                  # -(1/2) <p1^2 (Z/r1) p2^2> and its (1 <-> 2) term
    tens = 2 * zm * av["grad1_r1m1_B_grad2"]
    delta = 2 * (zm / 4) * ((E + av["rm1"] + zm ** 2 * (-7 + 9 * ln2)) * av["d0"] - (zm + 1) * av["d1"]
                            + av["dp"] / 2)
    parts = {"E4(<2/r> - 4E)": E4term, "(Z/r1)(E-V)^2": ZEV2, "-X1/2": mX1, "-p1^2 Z/r1 p2^2 / 2": p2p2,
             "tensor": tens, "delta bracket": delta}
    if T1 is not None:
        parts["second order"] = T1
    base = mp.fsum(parts.values())
    pdp = {"(a) total L = 0": mp.mpf(0), "(b) l1 = 0": zm / 4 * av["P1b"],
           "no projection": zm / 4 * (av["P1b"] + av["P1c"])}
    return {"parts": parts, "X1": X1, "pdp": pdp, "D1": {k: base + v for k, v in pdp.items()},
            "B1": mp.sqrt(2) * zm ** 2 * 2 * av["d0"] / 4, "C1": zm ** 3 * 2 * av["d0"] / 4}


def hydrogen_reading():
    """Section 9's one-electron D1 term by term (SymPy), as printed there: a reminder of the target split."""
    import sympy as sp
    z = sp.symbols("Z", positive=True)
    terms = {"second order": 3 * z ** 6, "E4(-4E)": -z ** 6 / 4,
             "(Z/r)(E-V)^2": z ** 6 * (-sp.Rational(7, 4) - 4 * sp.log(2 * z)),
             "-X1/2": z ** 6 * (1 + 2 * sp.log(2 * z)),
             "delta bracket": z ** 6 * (-sp.Rational(15, 2) + 9 * sp.log(2))}
    return terms, sp.simplify(sum(terms.values()))


def main(omegas):
    for om in omegas:
        av = first_order(om)
        so = second_order(om)
        # E4 = <H_A> on psi: he_ea's first order (psi's own basis)
        ps = he_ea.PsiSide(om)
        E4, _ = he_ea.first_order(ps)
        res = d1_parts(av, E4, so["T1"] if so else None)
        print(f"omega_psi {om}  N_psi {av['N_psi']}  E {mp.nstr(av['E'], 15)}  <H_A> {mp.nstr(E4, 15)}  "
              f"seconds {av['seconds']}", flush=True)
        for k in ("r1m1", "rm1", "r1m2", "r1m1_r2m1", "r1m1_rm1", "r1m3_reg", "r1m1_r2m2", "r1m1_rm2", "r1m2_r2m1",
                  "r1m2_rm1", "r1m1_r2m1_rm1", "g1_r1m2", "g2_r1m2", "lap1_r1m1_lap2", "grad1_r1m1_B_grad2",
                  "d0", "d1", "dp", "P1b", "P1c"):
            print(f"  {k:20s} {mp.nstr(av[k], 15)}")
        print(f"  X1 {mp.nstr(res['X1'], 15)}   closed form / radial route - 1 (r1m2, r1m2_r2m1, r1m2_rm1, g2_r1m2): "
              + ", ".join(mp.nstr(x, 3) for x in av["check_r1m2"]))
        if so:
            print(f"  second order on R(10; 8) + D5 (N {so['N_resp']}): E'_A {mp.nstr(so['EA'], 15)}, "
                  f"K part of E'_A {mp.nstr(so['EA_K_share'], 15)}, T1 {mp.nstr(so['T1'], 15)}  seconds {so['seconds']}")
        else:
            print("  second order: no stored b for this psi")
        for k, v in res["parts"].items():
            print(f"  part {k:24s} {mp.nstr(v, 12)}")
        for k, v in res["D1"].items():
            print(f"  D1 {k:18s} {mp.nstr(v, 12)}   (p d p term {mp.nstr(res['pdp'][k], 10)})"
                  + ("" if so else "   [without the second-order term]"))
        print(f"  B1 {mp.nstr(res['B1'], 12)}  C1 {mp.nstr(res['C1'], 12)}", flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "series":
        second_order_series(int(sys.argv[2]) if len(sys.argv) > 2 else 7)
    else:
        main([int(a) for a in sys.argv[1:]] or [5])
