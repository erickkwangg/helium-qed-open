"""W3c run 32: how far psi's own D_1 of P_L1 lies from appendix A's printed D_1 on the same psi, measured on the helium
rows by differences between trial functions (NOTES.md section 43). Blind to the lead (NOTES.md section 0). No integral
over k and no value of E_L1 is formed here.

Why. Rule HE-E1 must subtract D_1/k and cannot fit it (section 42: on He+'s exact rows a fitted D_1 is off by 0.1 to
0.3, and on helium the rows fix it only to about +-3, section 41), and an error of 1 in D_1 moves E_L1 by about 3.1
(section 42). Appendix A's D_1 (he_d1.py, section 41) assumes an eigenstate. The rows on a trial function psi follow
psi's own D_1(psi) = D_1,pr(psi) + g(psi), where the gap g is a term of psi's residual. For P_L2 the same gap was 12.9,
-1.93, 0.376 and -0.053 at omega_psi 3 to 6 (section 17), about 2 000 to 3 300 times psi's cusp error rho. Here g is
measured, not derived.

How. On one psi the rows' D_1 is lost among the k^-3/2 terms (E + F ln k)/k^1.5 (sections 40 and 42). Between two psi
on the same basis those terms nearly cancel (they are local properties of psi at the nuclei, which differ by about
10^-4 between S(5) and S(7)), and so does most of the basis's own error. So with psi's own A_1, B_1 and C_1,

    W(k) = k [k P_L1,N(k) - A_1(psi) - B_1(psi)/sqrt(k) - C_1(psi) ln k / k]  ->  D_1(psi) + (E + F ln k)/sqrt(k) + ...,

the difference dW between psi = S(a) and S(7) is fitted by dD + (dE + dF ln k)/sqrt(k) (+ dG/k), and
dg = dD - [D_1,pr(S(a)) - D_1,pr(S(7))]. Three psi give two differences. If g follows psi's cusp error, g ~ kappa rho
as for P_L2, both differences must give the same kappa, and then g(S(7)) = kappa rho(S(7)).

The constants: A_1(psi) = A_A + A_Q, both on psi directly (he_pl1_a: -2 <grad delta psi_A|grad psi>/N with delta psi_A on
R(10; 8) + D5, and a1_q; P_ver has no part of A_1, section 39); B_1(psi) = (Z^2/sqrt 2) d0 [1 - <d (psi1 + Z psi)^2>/(Z^2
<d psi^2>)] and C_1(psi) = (Z^3/2) d0 [1 + 3(c/Z - 1) - 2 rho] (section 42's forms, he_pl1_bown.moments; d0 = <4 pi
d3(r1)> from he_d1_output.txt). D_1,pr(psi): the first-order part from he_d1_output.txt (run 30) plus the second-order
term he_d1.second_order(omega_psi) on the same response basis as the rows' delta psi_A.

Rows: all three parts of P_L1,N from one solve per k, on rule HE-E2's `half` at omega 7 (N 848, which holds the ³Pᵒ
partners of psi up to omega_psi 7), for psi = S(5), S(6), S(7): k T_A,N and k T_Q,N as he_pl1_parts.rows, k P_ver,N with
<P^2>_N = b^T S^-1 b / N as section 39 favours (and with the exact <P^2>, printed) from one build of HB0, Qm, S
(he_pl1_fast.build). Solves: flint's floating-point solve at 320 bits (algorithm "approx", no error bound; it gave the
certified x to 60 digits in run 27), with one certified solve at k = 10^4 per psi as a check.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_d1_gap.py rows      (build, then three psi on three workers; about 17
          minutes on four cores; rows in he_el1_rows/d1_gap_half7.json, log copied by hand into he_d1_gap_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_d1_gap.py second 5 6 (D_1,pr's second-order term on S(5) and S(6),
          he_el1_rows/d1_gap_second.json; needs he_ea.py resp 5 10 and resp 6 10 first, for delta psi_A's b)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_d1_gap.py hep       (He+'s exact rows at KS, he_el1_rows/d1_gap_hep.json)
      python helium/checks/w3c/he_d1_gap.py fit       (W(k) per psi, the differences, the fits, dg and kappa, the test of
          section 42's dB_1 and dC_1, g(S(7)) under six models, and the direct fits against He+'s bias)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_d1_gap.py smoke 5   (a code test on a small basis; nothing stored)
Every number this file prints is an estimate on a finite basis.
"""
import contextlib
import io
import json
import multiprocessing as mpc
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl1_fast as F  # noqa: E402

ea, hv = F.ea, F.hv
KS = ["100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000", "20000", "30000", "50000", "100000",
      "300000", "1000000"]
PSIS = (5, 6, 7)
ROWS = os.path.join(HERE, "he_el1_rows", "d1_gap_half7.json")
SECOND = os.path.join(HERE, "he_el1_rows", "d1_gap_second.json")
HEP = os.path.join(HERE, "he_el1_rows", "d1_gap_hep.json")
CHECK_K = "10000"
_G = {}


def _psi_job(om):
    """All three parts of k P_L1,N at KS on _G's basis for psi = S(om), one approx solve per k (and a certified one at
    CHECK_K), with A_1's two parts on psi."""
    import he_pl1_a as pa
    hp, po = pa.hp, pa.po
    mp.mp.dps = ea.DPS
    t0 = time.time()
    fb, H, S, mats = _G["fb"], _G["H"], _G["S"], _G["mats"]
    n = len(fb)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ps = ea.PsiSide(om)
        N = ps.norm
        with open(os.path.join(HERE, "he_ea_rows", f"b_psi{om}_R10_8_D5.json")) as fh:
            dd = json.load(fh)
        bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(dd["keys"], dd["b"])}
        prims = ea.family(10, True, ea.DEEP[:5])
        rs = pa.response_side(ps, prims, [bmap[ea.key(f)] for f in prims])
        a1a = -2 * rs["grad_dA"] / N
        b = po.b_vector(fb, ps.basis, ps.x)
        flint.ctx.prec = 640
        d = po.b_vector(fb, prims, rs["c"])
        cq, bq, Qav = pa.q_side(ps, fb)
        qroute = max(abs(hp._mpf(e) - v) for e, v in zip(b, bq))
        cp = [ci - Qav * hp._mpf(bi) for ci, bi in zip(cq, b)]
        E = hv.fq(ps.E)
        vecs = [hv.basis_vec(f) for f in fb]
        _, QB = hv.mults(E)
        hs = hv.hb_scalar(ps.psi, E)
        HBav = mp.fsum(v for k, v in hs.items() if k != "g11_minus_g22") / N
        _, Gv = hv.psi_vectors(ps)
        q = [hv.mult(v, Gv, QB) for v in vecs]
        p2 = hv.mult(Gv, Gv, hv.ONE) / N
        a1q = pa.a1_q(om)
    t1 = time.time()
    flint.ctx.prec = 320
    arb = lambda x: flint.arb(mp.nstr(x, ea.DPS + 5))                      # noqa: E731
    Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
    HB0a = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["HB0"]])
    Qma = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["Qm"]])
    Sb = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["S"]])
    serr = max(abs(float((Sb[i, j] - Sa[i, j]).mid())) for i in range(n) for j in range(n))
    ba = flint.arb_mat([[b[i]] for i in range(n)])
    da = flint.arb_mat([[d[i]] for i in range(n)])
    ca = flint.arb_mat([[flint.arb(mp.nstr(cp[i], ea.DPS))] for i in range(n)])
    qa = flint.arb_mat([[arb(q[i])] for i in range(n)])
    Na, HBava, p2a = arb(N), arb(HBav), arb(p2)
    Ea = flint.arb(mp.nstr(ps.E, ea.DPS + 5))
    bSb = (ba.transpose() * Sa.solve(ba))[0, 0] / Na

    def parts(k, x):
        M = HB0a + 2 * (Ea - k) * Qma - ((Ea - k) * (Ea - k) / 2 + HBava) * Sa
        core = ((x.transpose() * M * x)[0, 0] + 2 * (qa.transpose() * x)[0, 0] + k * (ba.transpose() * x)[0, 0]) / Na
        return (-2 * k * (da.transpose() * x)[0, 0] / Na, 2 * k * (ca.transpose() * x)[0, 0] / Na,
                k * (core - bSb / 2), k * (core - p2a / 2))
    out = {"omega_psi": om, "N": n, "N_psi": len(ps.basis), "E": mp.nstr(ps.E, 40), "a1a": mp.nstr(a1a, 30),
           "a1q": mp.nstr(a1q, 30), "Qav": mp.nstr(Qav, 30), "qroute": mp.nstr(qroute, 3), "serr": serr,
           "HB": mp.nstr(HBav, 30), "p2": mp.nstr(p2, 30), "bSb": bSb.str(30, radius=False),
           "EA": rs["EA"].str(20, radius=False), "rows": {}}
    lines = []
    for kk in _G.get("ks", KS):
        t = time.time()
        k = flint.arb(kk)
        x = (Ha - (Ea - k) * Sa).solve(ba, algorithm="approx")
        ta, tq, pv, pve = parts(k, x)
        out["rows"][kk] = {"kTA": ta.str(30, radius=False), "kTQ": tq.str(30, radius=False),
                           "kPver_N": pv.str(30, radius=False), "kPver_exact": pve.str(30, radius=False)}
        lines.append(f"  k {kk:>7s}  k T_A,N = {ta.str(16, radius=False)}   k T_Q,N = {tq.str(16, radius=False)}   "
                     f"k P_ver,N(<P^2>_N) = {pv.str(16, radius=False)}   ({time.time() - t:.0f} s)")
        if kk == CHECK_K:
            t = time.time()
            xc = (Ha - (Ea - k) * Sa).solve(ba)
            ref = parts(k, xc)
            dif = max(abs(float((u - v).mid())) for u, v in zip(ref, (ta, tq, pv)))
            rad = max(float(u.rad()) for u in ref[:3])
            out["check"] = {"k": kk, "max_diff": dif, "max_rad": rad}
            lines.append(f"    certified solve at k {kk}: largest difference from the approx parts {dif:.1e}, largest "
                         f"radius {rad:.1e} ({time.time() - t:.0f} s)")
    head = (f"psi S({om}) N_psi {len(ps.basis)}; ³Pᵒ half at omega 7, N {n}; seconds: vectors {t1 - t0:.0f}, solves "
            f"{time.time() - t1:.0f}; built S against po.py's exact S: max |difference| {serr:.1e}; Q route with Q -> 1 "
            f"against po.b_vector: {mp.nstr(qroute, 3)}\n"
            f"  E'_A (response R(10; 8) + D5) = {rs['EA'].str(16, radius=False)}   A_A = {mp.nstr(a1a, 16)}   A_Q = "
            f"{mp.nstr(a1q, 16)}   A_1 = {mp.nstr(a1a + a1q, 16)}\n"
            f"  <H_B> = {mp.nstr(HBav, 16)}   <P^2> = {mp.nstr(p2, 16)}   b^T S^-1 b / N = {bSb.str(16, radius=False)}")
    return om, head + "\n" + "\n".join(lines) + "\n", out, buf.getvalue()


def rows(workers=3, build_workers=4):
    import he_pl2_ladder as hl
    import he_pl1_a as pa
    po = pa.po
    mp.mp.dps = ea.DPS
    t0 = time.time()
    fb = hl.basis(7, "half", 4, 1, 1)
    print(f"he_d1_gap rows: rule HE-E2's half ladder at omega 7, N {len(fb)}; psi = S(5), S(6), S(7); k = {', '.join(KS)}",
          flush=True)
    mats, tb = F.build(fb, build_workers)
    print(f"  build of HB0, Qm, S in {tb:.0f} s", flush=True)
    t1 = time.time()
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    print(f"  po.py's H and S in {time.time() - t1:.0f} s", flush=True)
    _G.update({"fb": fb, "H": H, "S": S, "mats": mats})
    res = {}
    with mpc.get_context("fork").Pool(workers, maxtasksperchild=1) as pool:
        for om, txt, out, _ in pool.imap_unordered(_psi_job, PSIS):
            res[om] = (txt, out)
    for om in PSIS:
        print(res[om][0], end="", flush=True)
    os.makedirs(os.path.dirname(ROWS), exist_ok=True)
    with open(ROWS, "w") as fh:
        json.dump({str(om): res[om][1] for om in PSIS}, fh, indent=1)
    print(f"total {time.time() - t0:.0f} s; rows stored in {os.path.relpath(ROWS, HERE)}", flush=True)


def smoke(om=5):
    """A code test on a small ³Pᵒ basis (psi's own pair at omega 2, N 40 or so): every part at two k, nothing stored."""
    import he_pl1_a as pa
    po = pa.po
    mp.mp.dps = ea.DPS
    fb = po.po_set(2, "5/2", "4/5") + po.po_set(2, "4/5", "5/2")
    mats, tb = F.build(fb, 2, verbose=False)
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    _G.update({"fb": fb, "H": H, "S": S, "mats": mats, "ks": ["100", CHECK_K]})
    om, txt, out, log = _psi_job(om)
    print(f"smoke: N {len(fb)}, build {tb:.0f} s")
    print(txt, end="")


_HROWS = None


def _hep_kp(kk):
    with mp.workdps(60):
        return kk, [mp.nstr(v, 50) for v in _HROWS.kp(mp.mpf(kk))]


def hep(workers=4):
    """He+ (Z = 2) exact k P_L1 at KS on rule H-E1's L96 (hyd_el1.Rows, 60 digits; [direct p^4 form, eom form]), stored:
    the calibration of fit()'s forms, where D_1 is known (section 9's projected D_1)."""
    import hyd_el1
    global _HROWS
    mp.mp.dps = 60
    _HROWS = hyd_el1.Rows(2, hyd_el1.L96)
    t0 = time.time()
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = dict(pool.map(_hep_kp, KS, chunksize=1))
    with open(HEP, "w") as fh:
        json.dump({"what": "He+ (Z = 2) exact k P_L1(k) on hyd_el1's L96 (60 digits): [direct p^4 form, eom form], at "
                           "he_d1_gap.KS (W3c run 32)", "rows": vals}, fh, indent=0)
    print(f"He+ rows at {len(KS)} k in {time.time() - t0:.0f} s; stored in {os.path.relpath(HEP, HERE)}")


def second(om):
    """D_1,pr's second-order term on S(om), on the rows' response basis R(10; 8) + D5 (he_d1.second_order), stored."""
    import he_d1
    r = he_d1.second_order(om)
    print(f"psi S({om}) on R(10; 8) + D5: N_resp {r['N_resp']}, E'_A {mp.nstr(r['EA'], 16)}, T1 {mp.nstr(r['T1'], 16)}, "
          f"seconds {r['seconds']}", flush=True)
    st = json.load(open(SECOND)) if os.path.exists(SECOND) else {}
    st[str(om)] = {"EA": mp.nstr(r["EA"], 20), "T1": mp.nstr(r["T1"], 20), "seconds": r["seconds"]}
    with open(SECOND, "w") as fh:
        json.dump(st, fh, indent=1)


def printed_d1(path=os.path.join(HERE, "he_d1_output.txt")):
    """From run 30's output: per omega_psi the first-order part of appendix A's D_1 (reading (a)) and d0; and T1 for S(7)."""
    lines = open(path, encoding="utf-8").read().split("\n")
    first, d0, t1 = {}, {}, {}
    om = None
    for line in lines:
        s = line.split()
        if line.startswith("omega_psi "):
            om = int(s[1])
        elif om is not None and len(s) == 2 and s[0] == "d0":
            d0[om] = mp.mpf(s[1])
        elif om is not None and line.startswith("  D1 (a) total L = 0"):
            v = mp.mpf(s[6])
            if "[without the second-order term]" in line:
                first[om] = v
            else:
                first[om] = v - t1[om]
        elif om is not None and line.startswith("  part second order"):
            t1[om] = mp.mpf(s[3])
    return first, d0, t1


def lsq(xs, ys, cols):
    """Least squares with equal weights; returns the coefficients and the rms residual."""
    A = mp.matrix([[c(x) for c in cols] for x in xs])
    y = mp.matrix(ys)
    At = A.T
    coef = mp.lu_solve(At * A, At * y)
    res = [ys[i] - sum(coef[j] * cols[j](xs[i]) for j in range(len(cols))) for i in range(len(xs))]
    return [coef[j] for j in range(len(cols))], mp.sqrt(mp.fsum(r * r for r in res) / len(res))


FORMS = {
    "D + E/sqrt(k)": [lambda k: 1, lambda k: 1 / mp.sqrt(k)],
    "D + (E + F ln k)/sqrt(k)": [lambda k: 1, lambda k: 1 / mp.sqrt(k), lambda k: mp.log(k) / mp.sqrt(k)],
    "D + (E + F ln k)/sqrt(k) + G/k": [lambda k: 1, lambda k: 1 / mp.sqrt(k), lambda k: mp.log(k) / mp.sqrt(k),
                                       lambda k: 1 / k],
    "D + (E + F ln k)/sqrt(k) + (G + H ln k)/k": [lambda k: 1, lambda k: 1 / mp.sqrt(k), lambda k: mp.log(k) / mp.sqrt(k),
                                                  lambda k: 1 / k, lambda k: mp.log(k) / k],
    "D + a k + E/sqrt(k)": [lambda k: 1, lambda k: k, lambda k: 1 / mp.sqrt(k)],
    "D + a k + (E + F ln k)/sqrt(k)": [lambda k: 1, lambda k: k, lambda k: 1 / mp.sqrt(k),
                                       lambda k: mp.log(k) / mp.sqrt(k)],
    "D + a k + (E + F ln k)/sqrt(k) + G/k": [lambda k: 1, lambda k: k, lambda k: 1 / mp.sqrt(k),
                                             lambda k: mp.log(k) / mp.sqrt(k), lambda k: 1 / k],
}
WINDOWS = [("100", "3000"), ("100", "10000"), ("300", "10000"), ("300", "30000"), ("1000", "100000"),
           ("100", "100000"), ("1000", "1000000"), ("3000", "1000000")]


def fit(path=ROWS):
    import he_pl1_bown
    import he_d2
    mp.mp.dps = 30
    Z = he_d2.Z
    st = json.load(open(path))
    sec = json.load(open(SECOND)) if os.path.exists(SECOND) else {}
    first, d0s, t1s = printed_d1()
    print("he_d1_gap fit: W(k) = k [k P_L1,N - A_1(psi) - B_1(psi)/sqrt(k) - C_1(psi) ln k / k] on half at omega 7, "
          "<P^2>_N in P_ver,N")
    cons, W, dpr, cusp = {}, {}, {}, {}
    for om in PSIS:
        r = st[str(om)]
        m00, m01, m11, _ = he_pl1_bown.moments(om)
        mp.mp.dps = 30
        c = -m01 / m00
        rho = m11 / (Z ** 2 * m00) - 1
        dev = (m11 + 2 * Z * m01 + Z ** 2 * m00) / (Z ** 2 * m00)
        d0 = d0s[om]
        A1 = mp.mpf(r["a1a"]) + mp.mpf(r["a1q"])
        B1 = Z ** 2 / mp.sqrt(2) * d0 * (1 - dev)
        C1 = mp.mpf(Z) ** 3 / 2 * d0 * (1 + 3 * (c / Z - 1) - 2 * rho)
        cons[om] = (A1, B1, C1)
        cusp[om] = (c / Z - 1, rho)
        T1 = mp.mpf(sec[str(om)]["T1"]) if str(om) in sec else t1s.get(om)
        dpr[om] = first[om] + T1 if T1 is not None else None
        W[om] = {}
        for kk in KS:
            k = mp.mpf(kk)
            row = r["rows"][kk]
            kP = mp.mpf(row["kTA"]) + mp.mpf(row["kTQ"]) + mp.mpf(row["kPver_N"])
            W[om][kk] = k * (kP - A1 - B1 / mp.sqrt(k) - C1 * mp.log(k) / k)
        print(f"  S({om}): A_1 = {mp.nstr(A1, 15)}  B_1(psi) = {mp.nstr(B1, 12)}  C_1(psi) = {mp.nstr(C1, 12)}  "
              f"(d0 {mp.nstr(d0, 12)}; c/Z - 1 {mp.nstr(c / Z - 1, 4)}, rho {mp.nstr(rho, 4)});  D_1,pr = "
              f"{mp.nstr(dpr[om], 10) if dpr[om] is not None else 'n/a'} (first-order part {mp.nstr(first[om], 10)}, "
              f"T1 {mp.nstr(T1, 10) if T1 is not None else 'n/a'});  certified check at k {r['check']['k']}: "
              f"{r['check']['max_diff']:.1e}")
    print("\n  k        " + "".join(f"W, S({om})".rjust(18) for om in PSIS)
          + "".join(f"W(S({a})) - W(S(7))".rjust(22) for a in PSIS[:-1]))
    for kk in KS:
        print(f"  {kk:>8s} " + "".join(mp.nstr(W[om][kk], 10).rjust(18) for om in PSIS)
              + "".join(mp.nstr(W[a][kk] - W[7][kk], 8).rjust(22) for a in PSIS[:-1]))
    print("\nfits of dW(k) = W(S(a)) - W(S(7)) on the rows of each window (equal weights); dD_pr = D_1,pr(S(a)) - "
          "D_1,pr(S(7)); dg = dD - dD_pr")
    out = {}
    for a in PSIS[:-1]:
        ddpr = dpr[a] - dpr[7] if dpr[a] is not None else None
        print(f"  S({a}) - S(7): dD_pr = {mp.nstr(ddpr, 6) if ddpr is not None else 'n/a'};  rho(S({a})) - rho(S(7)) = "
              f"{mp.nstr(cusp[a][1] - cusp[7][1], 4)}")
        for name, cols in FORMS.items():
            for lo, hi in WINDOWS:
                ks = [kk for kk in KS if mp.mpf(lo) <= mp.mpf(kk) <= mp.mpf(hi)]
                if len(ks) < len(cols) + 2:
                    continue
                coef, rms = lsq([mp.mpf(kk) for kk in ks], [W[a][kk] - W[7][kk] for kk in ks], cols)
                dD = coef[0]
                dg = dD - ddpr if ddpr is not None else None
                kap = dg / (cusp[a][1] - cusp[7][1]) if dg is not None else None
                out[(a, name, lo, hi)] = (dD, dg, kap, rms)
                print(f"    {name:32s} k {lo:>5s} to {hi:>7s} ({len(ks):2d} rows): dD = {mp.nstr(dD, 6):>10s}   dg = "
                      f"{(mp.nstr(dg, 5) if dg is not None else 'n/a'):>10s}   kappa = dg/d(rho) = "
                      f"{(mp.nstr(kap, 5) if kap is not None else 'n/a'):>9s}   rms {mp.nstr(rms, 2)}"
                      + (f"   a = {mp.nstr(coef[1], 3)}" if "a k" in name else ""))
    print("\nthe model's dB_1 and dC_1 tested: the same differences with a free c ln k (an error in dC_1) and b sqrt(k) (an "
          "error in dB_1) added to the offset form; section 42's model predicts c = b = 0")
    base = FORMS["D + a k + (E + F ln k)/sqrt(k)"]
    tests = {"+ c ln k": base + [lambda k: mp.log(k)], "+ b sqrt(k)": base + [lambda k: mp.sqrt(k)],
             "+ c ln k + b sqrt(k)": base + [lambda k: mp.log(k), lambda k: mp.sqrt(k)]}
    for a in PSIS[:-1]:
        dB, dC = cons[a][1] - cons[7][1], cons[a][2] - cons[7][2]
        print(f"  S({a}) - S(7): the model's dB_1 = {mp.nstr(dB, 5)}, dC_1 = {mp.nstr(dC, 5)}")
        for name, cols in tests.items():
            for lo, hi in (("100", "10000"), ("100", "30000"), ("300", "100000"), ("100", "100000")):
                ks = [kk for kk in KS if mp.mpf(lo) <= mp.mpf(kk) <= mp.mpf(hi)]
                coef, rms = lsq([mp.mpf(kk) for kk in ks], [W[a][kk] - W[7][kk] for kk in ks], cols)
                cs = coef[4:]
                lab = {"+ c ln k": ["c"], "+ b sqrt(k)": ["b"], "+ c ln k + b sqrt(k)": ["c", "b"]}[name]
                dgx = coef[0] - (dpr[a] - dpr[7])
                print(f"    {name:22s} k {lo:>5s} to {hi:>7s}: dD = {mp.nstr(coef[0], 6):>10s}   "
                      + "   ".join(f"{l} = {mp.nstr(v, 3)}" for l, v in zip(lab, cs)) + f"   rms {mp.nstr(rms, 2)}"
                      + f"   dg = {mp.nstr(dgx, 4)}, so kappa rho gives g(S(7)) = "
                        f"{mp.nstr(dgx * cusp[7][1] / (cusp[a][1] - cusp[7][1]), 3)}")
    rows_ = models(out, cusp, st)
    g7s = [g for _, g, _ in rows_]
    print(f"  so psi's own D_1(S(7)) = D_1,pr(S(7)) + g(S(7)) = {mp.nstr(dpr[7] + min(g7s), 9)} to "
          f"{mp.nstr(dpr[7] + max(g7s), 9)} (D_1,pr(S(7)) = {mp.nstr(dpr[7], 9)}, reading (a))")
    print(f"  in E_L1 at section 42's -3.07 per unit of D_1: the printed D_1 in place of psi's own on S(7) moves E_L1 by "
          f"{mp.nstr(-3.07 * min(g7s), 2)} to {mp.nstr(-3.07 * max(g7s), 2)} (0.005 in g: {mp.nstr(mp.mpf("-3.07") * mp.mpf("0.005"), 2)}; "
          f"0.05 in D_1: {mp.nstr(mp.mpf("-3.07") * mp.mpf("0.05"), 2)})")
    if os.path.exists(HEP):
        direct(W, dpr)
    return out


def models(out, cusp, st, form="D + a k + (E + F ln k)/sqrt(k)", kmax="100000"):
    """g(S(7)) and g(S(8)) from the two measured differences under four models of g. dg per pair: the mean of `form`
    over the windows that stop at or below kmax, with the spread of those windows. E(S(a)) - E(S(7)) are exact sums on psi."""
    import he_pl1_bown
    import he_d2
    Z = he_d2.Z
    mp.mp.dps = 30
    m8 = he_pl1_bown.moments(8)
    mp.mp.dps = 30
    c8, rho8 = -m8[1] / m8[0] / Z - 1, m8[2] / (Z ** 2 * m8[0]) - 1
    E = {om: mp.mpf(st[str(om)]["E"]) for om in PSIS}
    E[8] = mp.mpf(m8[3])
    cz = {om: cusp[om][0] for om in PSIS}
    rh = {om: cusp[om][1] for om in PSIS}
    cz[8], rh[8] = c8, rho8
    dg, sp = {}, {}
    for a in PSIS[:-1]:
        v = [out[(a, form, lo, hi)][1] for lo, hi in WINDOWS if (a, form, lo, hi) in out and mp.mpf(hi) <= mp.mpf(kmax)]
        dg[a] = mp.fsum(v) / len(v)
        sp[a] = (max(v) - min(v)) / 2
    print(f"\ng(psi) from the two differences ({form}, the {len(v)} windows up to k = {kmax}: mean and half-spread):")
    for a in PSIS[:-1]:
        print(f"  g(S({a})) - g(S(7)) = {mp.nstr(dg[a], 5)} +- {mp.nstr(sp[a], 2)}")
    print(f"  E(S(5)) - E(S(7)) = {mp.nstr(E[5] - E[7], 5)}, E(S(6)) - E(S(7)) = {mp.nstr(E[6] - E[7], 5)}, "
          f"E(S(7)) - E(S(8)) = {mp.nstr(E[7] - E[8], 5)};  S(8): c/Z - 1 = {mp.nstr(c8, 4)}, rho = {mp.nstr(rho8, 4)}")
    rows = []
    for a in PSIS[:-1]:
        k_ = dg[a] / (rh[a] - rh[7])
        rows.append((f"kappa rho (kappa from S({a}) - S(7) = {mp.nstr(k_, 4)})", k_ * rh[7], k_ * rh[8]))
    for a in PSIS[:-1]:
        k_ = dg[a] / (cz[a] - cz[7])
        rows.append((f"kappa (c/Z - 1) (kappa from S({a}) - S(7) = {mp.nstr(k_, 4)})", k_ * cz[7], k_ * cz[8]))
    # two-parameter models, solved exactly on the two differences; the energy model takes E(S(7)) - E_exact from the
    # geometric tail of psi's own energies (E(S(6)) - E(S(7)) times r/(1 - r), r = (E6 - E7)/(E5 - E6)), an estimate
    r = (E[6] - E[7]) / (E[5] - E[6])
    e7 = (E[6] - E[7]) * r / (1 - r)
    e8 = e7 - (E[7] - E[8])
    for name, x7, x8, xs in (("kappa rho + lambda (E - E_exact)", rh, None, E),
                             ("alpha (c/Z - 1) + beta rho", cz, None, rh)):
        M = mp.matrix([[x7[a] - x7[7], xs[a] - xs[7]] for a in PSIS[:-1]])
        sol = mp.lu_solve(M, mp.matrix([dg[a] for a in PSIS[:-1]]))
        if xs is E:
            g7, g8 = sol[0] * rh[7] + sol[1] * e7, sol[0] * rh[8] + sol[1] * e8
        else:
            g7, g8 = sol[0] * cz[7] + sol[1] * rh[7], sol[0] * cz[8] + sol[1] * rh[8]
        rows.append((f"{name} ({mp.nstr(sol[0], 4)}, {mp.nstr(sol[1], 4)})", g7, g8))
    print(f"  (E(S(7)) - E_exact = {mp.nstr(e7, 3)} from the geometric tail of psi's energies, ratio {mp.nstr(r, 3)})")
    for name, g7, g8 in rows:
        print(f"  model {name:62s}: g(S(7)) = {mp.nstr(g7, 4):>9s}   g(S(8)) = {mp.nstr(g8, 4):>9s}")
    g7s = [g for _, g, _ in rows]
    print(f"  over the models: g(S(7)) from {mp.nstr(min(g7s), 4)} to {mp.nstr(max(g7s), 4)}")
    return rows


def direct(W, dpr):
    """The same forms fitted to W itself (no difference): on He+, where W's limit is the known D_1 (the fit's bias),
    and on each helium psi (its D_1 against D_1,pr)."""
    import hyd_el1
    mp.mp.dps = 30
    ex = hyd_el1.constants(2)
    hr = json.load(open(HEP))["rows"]
    Wh = {}
    for kk in KS:
        k = mp.mpf(kk)
        kP = mp.mpf(hr[kk][0])
        Wh[kk] = k * (kP - ex["A1"] - ex["B1"] / mp.sqrt(k) - ex["C1"] * mp.log(k) / k)
    print(f"\ndirect fits of W(k) itself (no difference). He+ (Z = 2, exact rows, exact A_1, B_1, C_1; true D_1 = "
          f"{mp.nstr(ex['D1'], 10)}): the fit's D_1 - true D_1, its bias; helium: the fit's D_1 - D_1,pr(psi) and, in "
          f"brackets, that minus He+'s bias")
    print("  W(k) on He+: " + "  ".join(f"{kk}: {mp.nstr(Wh[kk], 8)}" for kk in KS))
    for name, cols in FORMS.items():
        for lo, hi in WINDOWS:
            ks = [kk for kk in KS if mp.mpf(lo) <= mp.mpf(kk) <= mp.mpf(hi)]
            if len(ks) < len(cols) + 2:
                continue
            xs = [mp.mpf(kk) for kk in ks]
            ch, rh = lsq(xs, [Wh[kk] for kk in ks], cols)
            line = f"    {name:32s} k {lo:>5s} to {hi:>7s}: He+ bias {mp.nstr(ch[0] - ex['D1'], 4):>10s} (rms {mp.nstr(rh, 2)})"
            for om in PSIS:
                c, r = lsq(xs, [W[om][kk] for kk in ks], cols)
                line += f"   S({om}) {mp.nstr(c[0] - dpr[om], 4):>9s} ({mp.nstr(c[0] - dpr[om] - ch[0] + ex['D1'], 3)})"
            print(line)


if __name__ == "__main__":
    if sys.argv[1] == "rows":
        rows()
    elif sys.argv[1] == "second":
        for om in sys.argv[2:]:
            second(int(om))
    elif sys.argv[1] == "fit":
        fit()
    elif sys.argv[1] == "hep":
        hep()
    elif sys.argv[1] == "smoke":
        smoke(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
