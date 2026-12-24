"""W3c run 33: the rows of rule HE-E1 (E_L1 of helium 2³S; the rule is he_el1.py's docstring, NOTES.md section 44).
Blind to the lead (NOTES.md section 0). This file makes rows only; he_el1.py forms the value from the stored rows.

What a row is. On a ³Pᵒ basis fb and for psi = S(omega_psi), one solve x = [H - (E - k) S]^-1 b per k gives all three
parts of P_L1,N(k) (sections 35 to 40, as he_d1_gap._psi_job, run 32, whose formulas this copies unchanged):
  T_A,N = -2 <delta psi_A|P x> / N   (delta psi_A on R(10; 8) + D5, he_ea_rows/b_psi{om}_R10_8_D5.json),
  T_Q,N = 2 <(Q - <Q>) psi|P x> / N,
  P_ver,N = [x^T M(k) x + 2 q^T x + k b^T x] / N - <P^2>_N / 2,  M(k) = HB0 + 2 (E - k) Qm - [(E - k)^2 / 2 + <H_B>] S,
with <P^2>_N = b^T S^-1 b / N (section 39); P_ver,N with the exact <P^2> is stored too. Rows store k times each part
at G(12)'s 36 nodes (he_el2.weights(), the same strings), and the parts themselves at k = 0 (the guard).

The sets (rule HE-E1): one build of HB0, Qm, S (he_pl1_fast.build) on `halfx` at omega 8 (N 1 066), which holds every
basis below (checked on the primitives); po.py's exact H and S on it once; each set from sub-matrices:
  x8   psi S(7) on halfx at omega 8 (N 1 066)   the value
  x7   psi S(7) on halfx at omega 7 (N 976)     the ³Pᵒ basis's omega step (P_ver's basis error, section 43)
  h7s7 psi S(7) on half at omega 7 (N 848)      the ladder step (with x7), and the omega_psi study
  h7s6 psi S(6) on half at omega 7 (N 848)      the omega_psi study
  h7s5 psi S(5) on half at omega 7 (N 848)      the omega_psi study
Solves: flint's floating-point solve at 320 bits (algorithm "approx"; section 38: it gave the certified x to 60 digits),
with one certified solve per set at the top node of P2 (k about 9 584) as a check, and the largest difference printed.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1_rows.py rows [GO_FILE]
          the build (about 10 minutes on four cores; HB0, Qm, S also kept in /tmp/w3c_el1_mats.pkl, not committed), then
          it waits until GO_FILE exists (default /tmp/w3c_el1_go; made by hand only after rule HE-E1 is pushed), then
          the five sets on three workers (run 33: four workers, each about 2.5 GB before its arb matrices, risked the
          runner's 16 GB, so the first start was stopped before any row and restarted from the stored build with three,
          and each worker now drops its exact and string copies after conversion; no formula changed); rows in
          he_el1_rows/el1_<set>.json, the log copied into he_el1_rows_output.txt
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1_rows.py smoke   (a code test on a small basis; nothing stored)
Every number this file prints is an estimate on a finite basis.
"""
import contextlib
import io
import json
import multiprocessing as mpc
import os
import pickle
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl1_fast as F  # noqa: E402

ea, hv = F.ea, F.hv
ROWS = os.path.join(HERE, "he_el1_rows")
BIG = ("halfx", 8)
SETS = {"x8": ("halfx", 8, 7), "x7": ("halfx", 7, 7), "h7s7": ("half", 7, 7), "h7s6": ("half", 7, 6),
        "h7s5": ("half", 7, 5)}
MATS_PKL = "/tmp/w3c_el1_mats.pkl"
_G = {}


def grid():
    """G(12)'s 36 k strings (he_el2.weights, the strings of rules HE-E2 and HE-E3) and the check node (P2's top)."""
    import he_el2
    W = he_el2.weights()
    ks = list(W)
    top = max((k for k in ks if W[k][0] == "P2"), key=lambda s: mp.mpf(s))
    return ks, top


def path(label):
    return os.path.join(ROWS, f"el1_{label}.json")


def sub_exact(M, idx):
    out = flint.fmpq_mat(len(idx), len(idx))
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            out[a, b] = M[i, j]
    return out


def _set_job(label):
    """One set of rows: all three parts of k P_L1,N at G(12)'s nodes and the parts at k = 0, with psi's constants."""
    import he_pl1_a as pa
    import he_pl2_ladder as hl
    hp, po = pa.hp, pa.po
    mp.mp.dps = ea.DPS
    ladder, omega, om = SETS[label]
    t0 = time.time()
    fb = hl.basis(omega, ladder, 4, 1, 1)
    idx = [_G["pos"][F._pkey(f)] for f in fb]
    mats = F.sub(_G["mats"], idx)
    H, S = sub_exact(_G["H"], idx), sub_exact(_G["S"], idx)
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
        VPOT = {(-1, 0, 0): F.Q(-F.Z), (0, -1, 0): F.Q(-F.Z), (0, 0, -1): F.Q(1)}
        pl1_0 = (-mp.mpf(5) / 2 * (ps.E - hv.integ(ps.psi, ps.psi, VPOT) / N)
                 - 2 * hv.integ(ps.psi, ps.psi, hv.RM1) / N)
    t1 = time.time()
    flint.ctx.prec = 320
    arb = lambda x: flint.arb(mp.nstr(x, ea.DPS + 5))                      # noqa: E731
    Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
    HB0a = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["HB0"]])
    Qma = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["Qm"]])
    Sb = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["S"]])
    serr = max(abs(float((Sb[i, j] - Sa[i, j]).mid())) for i in range(n) for j in range(n))
    del Sb, H, S, mats            # run 33: the exact and string copies are not needed after this (memory only)
    ba = flint.arb_mat([[b[i]] for i in range(n)])
    da = flint.arb_mat([[d[i]] for i in range(n)])
    ca = flint.arb_mat([[flint.arb(mp.nstr(cp[i], ea.DPS))] for i in range(n)])
    qa = flint.arb_mat([[arb(q[i])] for i in range(n)])
    Na, HBava, p2a = arb(N), arb(HBav), arb(p2)
    Ea = flint.arb(mp.nstr(ps.E, ea.DPS + 5))
    bSb = (ba.transpose() * Sa.solve(ba))[0, 0] / Na

    def parts(k, x):
        """The four parts (T_A, T_Q, P_ver with <P^2>_N, P_ver with the exact <P^2>) at k, not multiplied by k."""
        M = HB0a + 2 * (Ea - k) * Qma - ((Ea - k) * (Ea - k) / 2 + HBava) * Sa
        core = ((x.transpose() * M * x)[0, 0] + 2 * (qa.transpose() * x)[0, 0] + k * (ba.transpose() * x)[0, 0]) / Na
        return (-2 * (da.transpose() * x)[0, 0] / Na, 2 * (ca.transpose() * x)[0, 0] / Na, core - bSb / 2, core - p2a / 2)

    ks, top = grid()
    out = {"set": label, "ladder": ladder, "omega": omega, "omega_psi": om, "N": n, "N_psi": len(ps.basis),
           "E": mp.nstr(ps.E, 40), "a1a": mp.nstr(a1a, 30), "a1q": mp.nstr(a1q, 30), "Qav": mp.nstr(Qav, 30),
           "qroute": mp.nstr(qroute, 3), "serr": serr, "HB": mp.nstr(HBav, 30), "p2": mp.nstr(p2, 30),
           "bSb": bSb.str(30, radius=False), "EA": rs["EA"].str(20, radius=False), "PL1_0_closed": mp.nstr(pl1_0, 30),
           "rows": {}}
    t = time.time()
    x = (Ha - Ea * Sa).solve(ba, algorithm="approx")
    p0 = parts(flint.arb(0), x)
    out["k0"] = {"TA": p0[0].str(30, radius=False), "TQ": p0[1].str(30, radius=False),
                 "Pver_N": p0[2].str(30, radius=False), "Pver_exact": p0[3].str(30, radius=False)}
    s0 = p0[0] + p0[1] + p0[2]
    lines = [f"  k 0: T_A,N {p0[0].str(16, radius=False)}  T_Q,N {p0[1].str(16, radius=False)}  P_ver,N "
             f"{p0[2].str(16, radius=False)}  sum {s0.str(13, radius=False)}  closed form P_L1(0) {mp.nstr(pl1_0, 13)}  "
             f"difference {mp.nstr(mp.mpf(s0.str(30, radius=False)) - pl1_0, 4)}  ({time.time() - t:.0f} s)"]
    for kk in ks:
        t = time.time()
        k = flint.arb(kk)
        x = (Ha - (Ea - k) * Sa).solve(ba, algorithm="approx")
        pr = [k * v for v in parts(k, x)]
        out["rows"][kk] = {"kTA": pr[0].str(30, radius=False), "kTQ": pr[1].str(30, radius=False),
                           "kPver_N": pr[2].str(30, radius=False), "kPver_exact": pr[3].str(30, radius=False)}
        if kk == top:
            tc = time.time()
            xc = (Ha - (Ea - k) * Sa).solve(ba)
            ref = [k * v for v in parts(k, xc)]
            dif = max(abs(float((u - v).mid())) for u, v in zip(ref[:3], pr[:3]))
            rad = max(float(u.rad()) for u in ref[:3])
            out["check"] = {"k": kk, "max_diff": dif, "max_rad": rad}
            lines.append(f"  certified solve at k {mp.nstr(mp.mpf(kk), 8)}: largest difference from the approx parts "
                         f"{dif:.1e}, largest radius {rad:.1e} ({time.time() - tc:.0f} s)")
    lines.append(f"  {len(ks)} nodes, solves {time.time() - t1:.0f} s")
    head = (f"set {label}: psi S({om}) N_psi {len(ps.basis)}; ³Pᵒ {ladder} at omega {omega}, N {n}; seconds: vectors "
            f"{t1 - t0:.0f}; built S against po.py's exact S: max |difference| {serr:.1e}; Q route with Q -> 1 against "
            f"po.b_vector: {mp.nstr(qroute, 3)}\n"
            f"  E'_A (response R(10; 8) + D5) = {rs['EA'].str(16, radius=False)}   A_A = {mp.nstr(a1a, 16)}   A_Q = "
            f"{mp.nstr(a1q, 16)}   A_1 = {mp.nstr(a1a + a1q, 16)}\n"
            f"  <H_B> = {mp.nstr(HBav, 16)}   <P^2> = {mp.nstr(p2, 16)}   b^T S^-1 b / N = {bSb.str(16, radius=False)}")
    os.makedirs(ROWS, exist_ok=True)
    with open(path(label), "w") as fh:
        json.dump(out, fh, indent=1)
    return label, head + "\n" + "\n".join(lines) + "\n", buf.getvalue()


def rows(go="/tmp/w3c_el1_go", workers=3, build_workers=4):
    import he_pl2_ladder as hl
    import he_pl1_a as pa
    po = pa.po
    mp.mp.dps = ea.DPS
    t0 = time.time()
    fb = hl.basis(BIG[1], BIG[0], 4, 1, 1)
    pos = {F._pkey(f): m for m, f in enumerate(fb)}
    assert len(pos) == len(fb)
    for label, (ladder, omega, _) in SETS.items():
        missing = [f for f in hl.basis(omega, ladder, 4, 1, 1) if F._pkey(f) not in pos]
        assert not missing, (label, len(missing))
    print(f"he_el1_rows: one build on {BIG[0]} at omega {BIG[1]}, N {len(fb)}; every set's basis lies inside it (checked "
          f"on the primitives); sets {', '.join(f'{k} = {v}' for k, v in SETS.items())}", flush=True)
    if os.path.exists(MATS_PKL):
        with open(MATS_PKL, "rb") as fh:
            mats = pickle.load(fh)
        print(f"  HB0, Qm, S read from {MATS_PKL}", flush=True)
    else:
        mats, tb = F.build(fb, build_workers)
        print(f"  build of HB0, Qm, S in {tb:.0f} s", flush=True)
        with open(MATS_PKL, "wb") as fh:
            pickle.dump(mats, fh)
    t1 = time.time()
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    print(f"  po.py's H and S in {time.time() - t1:.0f} s", flush=True)
    _G.update({"fb": fb, "pos": pos, "mats": mats, "H": H, "S": S})
    tw = time.time()
    while not os.path.exists(go):
        time.sleep(10)
    print(f"  waited {time.time() - tw:.0f} s for {go} (rule HE-E1 pushed first)", flush=True)
    order = sorted(SETS, key=lambda s: -len(hl.basis(SETS[s][1], SETS[s][0], 4, 1, 1)))
    with mpc.get_context("fork").Pool(workers, maxtasksperchild=1) as pool:
        for label, txt, _ in pool.imap_unordered(_set_job, order):
            print(txt, end="", flush=True)
    print(f"total {time.time() - t0:.0f} s; rows stored in {os.path.relpath(ROWS, HERE)}/el1_*.json", flush=True)


def smoke(om=5):
    """A code test on a small ³Pᵒ basis (psi's own pair at omega 2, both orders): every part at k = 0 and the check
    node, nothing stored."""
    import he_pl1_a as pa
    po = pa.po
    global SETS, ROWS
    mp.mp.dps = ea.DPS
    fb = po.po_set(2, "5/2", "4/5") + po.po_set(2, "4/5", "5/2")
    mats, tb = F.build(fb, 2, verbose=False)
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    pos = {F._pkey(f): m for m, f in enumerate(fb)}
    _G.update({"fb": fb, "pos": pos, "mats": mats, "H": H, "S": S})
    import he_pl2_ladder as hl
    real_basis = hl.basis
    hl.basis = lambda *a, **k: fb
    SETS = {"smoke": ("small", 2, om)}
    ROWS = "/tmp/w3c_el1_smoke"
    try:
        label, txt, _ = _set_job("smoke")
    finally:
        hl.basis = real_basis
    print(f"smoke: N {len(fb)}, build {tb:.0f} s")
    print(txt, end="")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "smoke"
    if mode == "rows":
        rows(*(sys.argv[2:3]))
    elif mode == "smoke":
        smoke(*(int(a) for a in sys.argv[2:3]))
    else:
        raise SystemExit(__doc__)
