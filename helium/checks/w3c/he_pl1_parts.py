"""W3c run 29: P_pwf's two parts T_A and T_Q at large k, part by part, on two of rule HE-E2's ³Pᵒ ladders, for rule
HE-E1's tail (NOTES.md section 40). Blind to the lead. Off-grid diagnostics only: no integral over k, no value of E_L1.

Run 28 set the stored rows of P_L1,N = T_A,N + T_Q,N + P_ver,N on `half` at omega 7 (psi = S(7)) against
A_1 + B_1/sqrt(k) + (C_1 ln k + D_1)/k with the printed B_1, C_1 (YPP18 appendix A) and found the implied D_1 drifting
(-172.8, -166.6, -152.3 at k = 10^2, 10^3, 10^4; he_pl1_cn.py tailcheck). The basis limits of k T_Q,N are 2.4e-3 (`half`)
and 6.2e-4 (`halfx`) off A_1's Q part (section 35), so one suspect was that offset setting in. This file tells the
parts apart:

    k T_A,N(k) = -2 k d^T [H - (E - k) S]^-1 b / N,     k T_Q,N(k) = 2 k c'^T [H - (E - k) S]^-1 b / N

(he_pl1_a.py's vectors and conventions: d from delta psi_A on R(10; 8) + D5, c' = c - <Q> b by parts), one certified
320-bit solve per k shared by both parts, at k = 10^2 to 10^6 (half-decades 1, 3 times a power of ten; none is a node
of G(12), whose nodes are irrational and lie below K = 10^4), on `half` and `halfx` at omega 7. The rows at 10^2, 10^3
and 10^4 must equal run 24's stored ones (he_pl1_a_output.txt), a check of this file. `table` then prints, per part,
R_X(k) = k X_N(k) - A_X (A_A, A_Q: A_1's two parts on psi, computed directly in run 24) and sqrt(k) R_X, the step
between the two ladders, and the sum with run 28's k P_ver,N (with <P^2>_N, decades only, `half`).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_parts.py rows LADDER   (half or halfx; 10 to 15 minutes; output
          appended by hand to he_pl1_parts_output.txt, numbers also in he_pl1_parts_rows/LADDER.json)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_parts.py rows half 4   (T_A only, delta psi_A's response basis
          with 4 of its 5 deep pairs, R(10; 8) + D4: does T_A's large-k form depend on it? about 8 minutes)
      python helium/checks/w3c/he_pl1_parts.py table    (from the stored json and run 24's and 28's stored outputs)
      python helium/checks/w3c/he_pl1_parts.py model    (the SymPy model of the per-part B and C)
Every number this file prints is an estimate on a finite basis.
"""
import json
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl1_a as pa  # noqa: E402

ea, hp, hl, po = pa.ea, pa.hp, pa.hl, pa.po
KS = ["100", "300", "1000", "3000", "10000", "30000", "100000", "300000", "1000000"]
ROWS = os.path.join(HERE, "he_pl1_parts_rows")


def rows(ladder, omega_psi=7, mmax=10, ndeep=5, prec=320, ks=KS):
    """T_A,N and T_Q,N at ks on hl.basis(max(5, omega_psi), ladder, 4, 1, 1), one solve per k for both parts. With
    ndeep < 5 (fewer deep pairs in delta psi_A's response basis, a test of T_A's large-k terms) T_Q is skipped."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    with open(os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R{mmax}_8_D5.json")) as fh:
        dd = json.load(fh)
    bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(dd["keys"], dd["b"])}
    ps = ea.PsiSide(omega_psi)
    prims = ea.family(mmax, True, ea.DEEP[:ndeep])
    rs = pa.response_side(ps, prims, [bmap[ea.key(f)] for f in prims])
    N = ps.norm
    a1a = -2 * rs["grad_dA"] / N                       # A_1's delta psi_A part on psi, directly (run 24's check (5))
    t1 = time.time()
    fb = hl.basis(max(5, omega_psi), ladder, 4, 1, 1)
    n = len(fb)
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    b = po.b_vector(fb, ps.basis, ps.x)
    flint.ctx.prec = 640
    d = po.b_vector(fb, prims, rs["c"])
    qpart = ndeep == 5
    if qpart:
        cq, bq, Qav = pa.q_side(ps, fb)
        qroute = max(abs(hp._mpf(e) - v) for e, v in zip(b, bq))
        cp = [ci - Qav * hp._mpf(bi) for ci, bi in zip(cq, b)]
    else:
        cp, qroute, Qav = [mp.mpf(0)] * n, mp.mpf(0), mp.mpf(0)
    t2 = time.time()
    flint.ctx.prec = prec
    Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
    ba = flint.arb_mat([[b[i]] for i in range(n)])
    da = flint.arb_mat([[d[i]] for i in range(n)])
    ca = flint.arb_mat([[flint.arb(mp.nstr(cp[i], ea.DPS))] for i in range(n)])
    Ea = flint.arb(mp.nstr(ps.E, ea.DPS + 5))
    Na = flint.arb(mp.nstr(N, ea.DPS))
    y = Sa.solve(ba)
    lim_a = -2 * (da.transpose() * y)[0, 0] / Na
    lim_q = 2 * (ca.transpose() * y)[0, 0] / Na
    print(f"rows: psi S({omega_psi}) N_psi {len(ps.basis)}, response R({mmax}; 8) + D{ndeep} (N {rs['n']}),"
          f" ³Pᵒ {ladder} at omega {max(5, omega_psi)} (N {n}); seconds: response {t1 - t0:.0f}, vectors {t2 - t1:.0f}",
          flush=True)
    if qpart:
        print(f"  Q route with Q -> 1 against po.b_vector: max difference {mp.nstr(qroute, 3)};  <Q> = {mp.nstr(Qav, 16)}")
    else:
        print("  (T_Q skipped: it does not depend on delta psi_A's basis; its rows below print as 0)")
    print(f"  lim k T_A,N = -2 d^T S^-1 b / N = {lim_a.str(16, radius=False)}   A_1's delta psi_A part (direct)"
          f" = {mp.nstr(a1a, 16)}")
    print(f"  lim k T_Q,N = 2 c'^T S^-1 b / N = {lim_q.str(16, radius=False)}", flush=True)
    out = {"ladder": ladder, "omega_psi": omega_psi, "N": n, "a1a": mp.nstr(a1a, 30),
           "lim_a": lim_a.str(30, radius=False), "lim_q": lim_q.str(30, radius=False), "kTA": {}, "kTQ": {}, "rad": 0.0}
    for kk in ks:
        t3 = time.time()
        k = flint.arb(kk)
        x = (Ha - (Ea - k) * Sa).solve(ba)
        ta = -2 * k * (da.transpose() * x)[0, 0] / Na
        tq = 2 * k * (ca.transpose() * x)[0, 0] / Na
        out["kTA"][kk], out["kTQ"][kk] = ta.str(30, radius=False), tq.str(30, radius=False)
        out["rad"] = max(out["rad"], float(ta.rad()), float(tq.rad()))
        print(f"  k {kk:>7s}  k T_A,N = {ta.str(16, radius=False)}   k T_Q,N = {tq.str(16, radius=False)}"
              f"   ({time.time() - t3:.0f} s)", flush=True)
    print(f"  largest arb radius {out['rad']:.1e}; total {time.time() - t0:.0f} s", flush=True)
    os.makedirs(ROWS, exist_ok=True)
    with open(os.path.join(ROWS, f"{ladder}.json" if qpart else f"{ladder}_D{ndeep}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def _stored_run24(ladder):
    """Run 24's k T_A,N and k T_Q,N on `ladder` at omega 7, psi = S(7) (he_pl1_a_output.txt, the block with the Q part)."""
    lines = open(os.path.join(HERE, "he_pl1_a_output.txt"), encoding="utf-8").read().split("\n")
    head = f"rows: psi S(7), response R(10; 8) + D5, ³Pᵒ {ladder} at omega 7"
    starts = [i for i, line in enumerate(lines) if line.startswith(head)]
    ta, tq = {}, {}
    for s in starts:
        part = "A"
        for line in lines[s + 1:]:
            if line.startswith("rows:") or line.startswith("##"):
                break
            if "Q part" in line:
                part = "Q"
            if line.strip().startswith("k ") and ("k T_A,N = " in line or "k T_Q,N = " in line):
                tag = "k T_A,N = " if part == "A" else "k T_Q,N = "
                (ta if part == "A" else tq)[line.split()[1]] = mp.mpf(line.split(tag)[1].split()[0])
    return ta, tq


def _a1q():
    """A_1's Q part on psi = S(7), run 24's `a1q` (he_pl1_a_output.txt)."""
    lines = open(os.path.join(HERE, "he_pl1_a_output.txt"), encoding="utf-8").read().split("\n")
    s = max(i for i, line in enumerate(lines) if line.startswith("psi S(7) N_psi 120"))
    line = next(line for line in lines[s:] if "A1's Q part" in line)
    return mp.mpf(line.split("/ N = ")[1].split()[0])


def _pver():
    """Run 28's k P_ver,N with <P^2>_N on `half` at omega 7, psi = S(7) (he_pl1_cn_output.txt, `table`)."""
    lines = open(os.path.join(HERE, "he_pl1_cn_output.txt"), encoding="utf-8").read().split("\n")
    line = next(line for line in lines if line.startswith("  psi S(7) basis omega 7:  k 100:"))
    fields = [q.split() for q in line.split(":  ", 1)[1].split("   ")]          # ["k", "100:", "-3.04..."]
    return {f[1].rstrip(":"): mp.mpf(f[2]) for f in fields}


def _b1c1():
    """B_1 and C_1 as printed (appendix A) with run 22's d_0 on psi = S(7) (he_pl1_ops_output.txt)."""
    lines = open(os.path.join(HERE, "he_pl1_ops_output.txt"), encoding="utf-8").read().split("\n")
    s = max(i for i, line in enumerate(lines) if line.startswith("omega_psi 7 "))
    vals = {}
    for line in lines[s + 1:]:
        if line.startswith("omega_psi"):
            break
        f = line.split()
        if f and f[0] in ("B1", "C1"):
            vals[f[0]] = mp.mpf(f[1])
    return vals["B1"], vals["C1"]


def model():
    """SymPy: the large-k terms that the leading singular parts at one nucleus give in T_A and T_Q (a model, not a
    derivation of the full constants). Near r1 = 0: psi ~ psi0 (1 - Z r1) (Kato's cusp), (Q - <Q>) psi ~ -(Z/4) psi0 / r1,
    delta psi_A ~ -(Z^2/2) psi0 ln r1 (the one-electron solution of NOTES.md section 9). With the 3D Fourier transforms
    F[r^l] = 2^(l+3) pi^(3/2) Gamma((l+3)/2) / Gamma(-l/2) p^(-l-3) (F[ln r] = lim F[r^l]/l at p != 0) and the free
    propagator G ~ -1/(k + p^2/2) at large momentum,

        k T_Q - A_Q ~ -2 Int d^3p/(2 pi)^3 f_Q p^2 g (p^2/2) / (k + p^2/2),
        k T_A - A_A ~ +2 Int d^3p/(2 pi)^3 f_A p^2 g (p^2/2) / (k + p^2/2)

    (T_Q carries -2, T_A +2; psi0^2 stands for <delta^3(r1)> per electron). Returns B_Q / B_1 and C_A / C_1 per electron,
    with B_1 = sqrt(2) Z^2 pi psi0^2, C_1 = Z^3 pi psi0^2 (appendix A per electron). Not in the model: the Coulomb
    corrections to G (one power of Z more, so they enter C, not B) and everything that P_ver holds."""
    import sympy as sp
    p, k, lam, p0 = sp.symbols("p k lambda p0", positive=True)
    Z, psi0 = sp.symbols("Z psi0", positive=True)

    def Fr(l):
        l = sp.sympify(l)
        return 2 ** (l + 3) * sp.pi ** sp.Rational(3, 2) * sp.gamma((l + 3) / 2) / sp.gamma(-l / 2) * p ** (-l - 3)

    Finv, Fone, Fln = sp.simplify(Fr(-1)), sp.simplify(Fr(1)), sp.simplify(sp.limit(Fr(lam) / lam, lam, 0))
    assert sp.simplify(Finv - 4 * sp.pi / p ** 2) == 0 and sp.simplify(Fone + 8 * sp.pi / p ** 4) == 0
    assert sp.simplify(Fln + 2 * sp.pi ** 2 / p ** 3) == 0
    g, fQ, fA = -Z * psi0 * Fone, -(Z / 4) * psi0 * Finv, -(Z ** 2 / 2) * psi0 * Fln
    meas = 4 * sp.pi * p ** 2 / (2 * sp.pi) ** 3

    def corr(f, sgn):
        return sp.simplify(sgn * 2 * meas * f * p ** 2 * g * (p ** 2 / 2) / (k + p ** 2 / 2))

    iQ = sp.simplify(sp.integrate(corr(fQ, -1), (p, 0, sp.oo)))
    bq = sp.simplify(iQ * sp.sqrt(k) / (sp.sqrt(2) * Z ** 2 * sp.pi * psi0 ** 2))
    iA = sp.simplify(sp.integrate(corr(fA, +1), (p, p0, sp.oo)))           # cut at p0: the low end is not the model's
    ca = sp.simplify(sp.limit(iA * k / sp.log(k), k, sp.oo) / (Z ** 3 * sp.pi * psi0 ** 2))
    print(f"model (SymPy): F[1/r] = {Finv}, F[r] = {Fone}, F[ln r] = {Fln};  k T_Q - A_Q ~ {iQ}, so B_Q / B_1 = {bq};"
          f"  k T_A - A_A ~ {iA}, so C_A / C_1 = {ca} (and no 1/sqrt(k) term in T_A)")
    return bq, ca


def table():
    mp.mp.dps = 30
    R = {}
    for ladder in ("half", "halfx"):
        with open(os.path.join(ROWS, f"{ladder}.json")) as fh:
            R[ladder] = json.load(fh)
    a1a = mp.mpf(R["half"]["a1a"])
    a1q = _a1q()
    B1, C1 = _b1c1()
    print("table: P_pwf's parts at large k on `half` and `halfx` at omega 7, psi = S(7) (estimates)")
    print(f"  A_A = {mp.nstr(a1a, 12)} (A_1's delta psi_A part), A_Q = {mp.nstr(a1q, 12)} (its Q part), both on psi"
          f" directly (run 24); printed B_1 = {mp.nstr(B1, 10)}, C_1 = {mp.nstr(C1, 10)} (run 22's d_0 on S(7))")
    worst = mp.mpf(0)
    for ladder in ("half", "halfx"):
        ta, tq = _stored_run24(ladder)
        for kk in ("100", "1000", "10000"):
            for mine, old in ((R[ladder]["kTA"], ta), (R[ladder]["kTQ"], tq)):
                if kk in old:
                    worst = max(worst, abs(mp.mpf(mine[kk]) - old[kk]))
        print(f"  {ladder} (N {R[ladder]['N']}): lim k T_A,N - A_A = {mp.nstr(mp.mpf(R[ladder]['lim_a']) - a1a, 4)},"
              f"  lim k T_Q,N - A_Q = {mp.nstr(mp.mpf(R[ladder]['lim_q']) - a1q, 4)};  largest arb radius"
              f" {R[ladder]['rad']:.1e}")
    print(f"  check: these rows against run 24's stored ones at k = 10^2, 10^3, 10^4 (both parts, both ladders, as"
          f" printed to 16 digits): max |difference| {mp.nstr(worst, 3)}")
    print("  per part, R_X = k X_N - A_X and sqrt(k) R_X on `half`; then the ladder step halfx - half in k X_N:")
    for kk in KS:
        k = mp.mpf(kk)
        ra = mp.mpf(R["half"]["kTA"][kk]) - a1a
        rq = mp.mpf(R["half"]["kTQ"][kk]) - a1q
        sa = mp.mpf(R["halfx"]["kTA"][kk]) - mp.mpf(R["half"]["kTA"][kk])
        sq = mp.mpf(R["halfx"]["kTQ"][kk]) - mp.mpf(R["half"]["kTQ"][kk])
        print(f"    k {kk:>7s}: R_A = {mp.nstr(ra, 9):>13s}  sqrt(k) R_A = {mp.nstr(mp.sqrt(k) * ra, 8):>11s}   R_Q ="
              f" {mp.nstr(rq, 9):>13s}  sqrt(k) R_Q = {mp.nstr(mp.sqrt(k) * rq, 8):>11s}   step A {mp.nstr(sa, 3):>10s}"
              f"  step Q {mp.nstr(sq, 3):>10s}")
    pv = _pver()
    print("  the sum on `half` with run 28's k P_ver,N (<P^2>_N; decades only): k P_L1,N - A_1 and the implied D_1 ="
          " k (k P_L1,N - A_1 - B_1/sqrt(k)) - C_1 ln k, with A_1 = A_A + A_Q, and with the basis limits A_1,N instead:")
    out = {}
    a1n = {lad: mp.mpf(R[lad]["lim_a"]) + mp.mpf(R[lad]["lim_q"]) for lad in R}
    for kk in ("100", "1000", "10000", "100000", "1000000"):
        k = mp.mpf(kk)
        for lad in ("half", "halfx"):
            kp = mp.mpf(R[lad]["kTA"][kk]) + mp.mpf(R[lad]["kTQ"][kk]) + pv[kk]
            d1 = k * (kp - a1a - a1q - B1 / mp.sqrt(k)) - C1 * mp.log(k)
            d1n = k * (kp - a1n[lad] - B1 / mp.sqrt(k)) - C1 * mp.log(k)
            out[(lad, kk)] = (kp, d1, d1n)
        print(f"    k {kk:>7s}: k P_ver,N = {mp.nstr(pv[kk], 9):>12s}   half: k P_L1,N - A_1 = "
              f"{mp.nstr(out[('half', kk)][0] - a1a - a1q, 9):>12s}  D_1 implied {mp.nstr(out[('half', kk)][1], 7):>9s}"
              f" (with A_1,N {mp.nstr(out[('half', kk)][2], 7):>9s})   halfx: D_1 implied"
              f" {mp.nstr(out[('halfx', kk)][1], 7):>9s} (with A_1,N {mp.nstr(out[('halfx', kk)][2], 7):>9s})")
    res = fits(R, a1a, a1q, B1, C1, pv)
    pick = {"A": ("A", "1000", "1000000", "B = 0 B_1, with F"), "Q": ("Q", "1000", "100000", "B = 2 B_1"),
            "ver": ("ver", "1000", "1000000", "B = -1 B_1")}
    P_ = {X: res[key][0] for X, key in pick.items()}
    dsum = mp.fsum(P_[X]["D"] for X in P_)
    print(f"  with the fits {', '.join(f'{X}: k {v[1]}-{v[2]}, {v[3]}' for X, v in pick.items())}: D_A + D_Q + D_ver ="
          f" {mp.nstr(P_['A']['D'], 6)} + {mp.nstr(P_['Q']['D'], 6)} + {mp.nstr(P_['ver']['D'], 6)} = {mp.nstr(dsum, 6)};"
          f" the implied D_1 minus the fitted k^-3/2 terms ((E + F ln k)/sqrt(k) summed over the parts):")
    for kk in ("1000", "10000", "100000", "1000000"):
        k = mp.mpf(kk)
        corr = mp.fsum((P_[X].get("E", 0) + P_[X].get("F", 0) * mp.log(k)) / mp.sqrt(k) for X in P_)
        print(f"    k {kk:>7s}: implied D_1 {mp.nstr(out[('half', kk)][1], 7):>9s}, minus the k^-3/2 terms"
              f" {mp.nstr(out[('half', kk)][1] - corr, 7):>9s}")
    pq = P_["Q"]
    for kk in ("300000", "1000000"):
        k = mp.mpf(kk)
        fit = 2 * B1 / mp.sqrt(k) + (pq["C"] * mp.log(k) + pq["D"]) / k + pq["E"] * k ** mp.mpf(-1.5)
        print(f"  T_Q beyond its fit window (k 1000-100000, B = 2 B_1): at k {kk} R_Q - fit = "
              f"{mp.nstr(mp.mpf(R['half']['kTQ'][kk]) - a1q - fit, 3)} (`half`), "
              f"{mp.nstr(mp.mpf(R['halfx']['kTQ'][kk]) - a1q - fit, 3)} (`halfx`)")
    if os.path.exists(os.path.join(ROWS, "half_D4.json")):
        with open(os.path.join(ROWS, "half_D4.json")) as fh:
            d4 = json.load(fh)
        print(f"  delta psi_A's response basis, R(10; 8) + D4 against + D5 (T_A only, `half`): lim k T_A,N - A_A ="
              f" {mp.nstr(mp.mpf(d4['lim_a']) - mp.mpf(d4['a1a']), 4)} (D4's own direct A_A {mp.nstr(mp.mpf(d4['a1a']), 12)},"
              f" D5's {mp.nstr(a1a, 12)}); steps D5 - D4 in k T_A,N, and D4's k R_A - 2 C_1 ln k against D5's:")
        for kk in KS:
            k = mp.mpf(kk)
            st = mp.mpf(R["half"]["kTA"][kk]) - mp.mpf(d4["kTA"][kk])
            r5 = k * (mp.mpf(R["half"]["kTA"][kk]) - a1a) - 2 * C1 * mp.log(k)
            r4 = k * (mp.mpf(d4["kTA"][kk]) - mp.mpf(d4["a1a"])) - 2 * C1 * mp.log(k)
            print(f"    k {kk:>7s}: step {mp.nstr(st, 4):>11s}   D5 {mp.nstr(r5, 7):>9s}   D4 {mp.nstr(r4, 7):>9s}")
    return R, out



GUESS = {"A": (0, 2), "Q": (2, -1), "ver": (-1, 0)}     # (B_X / B_1, C_X / C_1): the split the rows suggest (a reading)


def lsq(ks, rs, terms, fixed):
    """Least squares for R(k) = B/sqrt(k) + (C ln k + D)/k + (E + F ln k)/k^(3/2) over the given terms; `fixed` the others
    (0 if absent). Returns the fitted values and the rms of R k^(3/2) (the form's own scale at large k)."""
    basis = {"B": lambda k: 1 / mp.sqrt(k), "C": lambda k: mp.log(k) / k, "D": lambda k: 1 / k,
             "E": lambda k: k ** mp.mpf(-1.5), "F": lambda k: mp.log(k) * k ** mp.mpf(-1.5)}
    w = [k ** mp.mpf(1.5) for k in ks]
    rows_ = [[basis[t](k) * wi for t in terms] for k, wi in zip(ks, w)]
    rhs = [(r - sum(v * basis[t](k) for t, v in fixed.items())) * wi for k, r, wi in zip(ks, rs, w)]
    A = mp.matrix(rows_)
    b = mp.matrix(rhs)
    x = mp.lu_solve(A.T * A, A.T * b)
    res = [rhs[i] - sum(A[i, j] * x[j] for j in range(len(terms))) for i in range(len(ks))]
    return {t: x[j] for j, t in enumerate(terms)}, mp.sqrt(mp.fsum(r ** 2 for r in res) / len(res))


def fits(R, a1a, a1q, B1, C1, pv):
    """Per part X, R_X = k X_N - A_X fitted on windows of `half`'s rows: all of B, C, D, E free (BCDE), or B fixed at the
    split of GUESS (CDE). The windows stop at 10^5 for T_A and T_Q (above it the ladders part, see the steps) and use
    the decades only for P_ver (run 28's rows)."""
    print("  fits per part on `half` (R_X = B/sqrt(k) + (C ln k + D)/k + E/k^1.5; rms of R k^1.5; estimates):")
    series = {"A": {kk: mp.mpf(R["half"]["kTA"][kk]) - a1a for kk in KS},
              "Q": {kk: mp.mpf(R["half"]["kTQ"][kk]) - a1q for kk in KS},
              "ver": dict(pv)}
    windows = {"A": (("1000", "100000"), ("3000", "100000"), ("300", "30000"), ("1000", "1000000")),
               "Q": (("1000", "100000"), ("3000", "100000"), ("300", "30000"), ("1000", "1000000")),
               "ver": (("1000", "1000000"), ("100", "100000"))}
    res = {}
    for X, wins in windows.items():
        keys = sorted(series[X], key=float)
        for lo, hi in wins:
            ks = [kk for kk in keys if float(lo) <= float(kk) <= float(hi)]
            kv, rv = [mp.mpf(kk) for kk in ks], [series[X][kk] for kk in ks]
            free = ("B", "C", "D", "E") if len(ks) >= 5 else ("B", "C", "D")
            forms = [(free, {}, "free"), (("C", "D", "E"), {"B": GUESS[X][0] * B1}, f"B = {GUESS[X][0]} B_1")]
            if len(ks) >= 6:
                forms.append((("C", "D", "E", "F"), {"B": GUESS[X][0] * B1}, f"B = {GUESS[X][0]} B_1, with F"))
            for terms, fixed, label in forms:
                p, rms = lsq(kv, rv, terms, fixed)
                res[(X, lo, hi, label)] = (p, rms)
                vals = "  ".join(f"{t} = {mp.nstr(p[t], 7)}" for t in terms)
                rel = "  ".join(f"{t}/{t}_1 = {mp.nstr(p[t] / (B1 if t == 'B' else C1), 5)}" for t in terms if t in "BC")
                print(f"    {X:>3s} k {lo}-{hi} ({len(ks)} k), {label}: {vals}   ({rel})   rms {mp.nstr(rms, 3)}")
    return res


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "rows":
        rows(sys.argv[2], ndeep=int(sys.argv[3]) if len(sys.argv) > 3 else 5)
    elif len(sys.argv) > 1 and sys.argv[1] == "model":
        model()
    elif len(sys.argv) > 1 and sys.argv[1] == "table":
        table()
    else:
        raise SystemExit(__doc__)
