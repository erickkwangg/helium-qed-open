"""W3c run 28: where the large-k constant of P_ver on a finite basis comes from, for rule HE-E1's choice (NOTES.md
sections 36 to 39). Blind to the lead. No integral over k and no value of E_L1.

On a finite ³Pᵒ basis P_ver,N(k) tends to c_N = (1/2)(b^T S^-1 b / N - <P^2>) as k -> infinity, not to 0 (section 36),
so k P_ver,N grows like c_N k. Rule HE-E1 must either keep <P^2> exact (the rows then carry c_N k) or use the basis's
own <P^2>_N = b^T S^-1 b / N (the rows then lose c_N at every k). Which is right depends on where the part of P psi
that the basis misses lies in energy. A model: a part P_perp with |P_perp|^2 / N = -2 c_N, alone in states of energy
E_perp above E, adds to the exact P_ver(k) the amount

    -(1/2) |P_perp|^2 / N * [E_perp / (E_perp + k)]^2,

that is c_N for k << E_perp and 0 for k >> E_perp (the terms chi (-k^2/2) chi - k <P psi|chi> - <P^2>/2 of P_ver on that
part alone; its H_B and Q_B terms are left out of the model). So the exact <P^2> is right if the missing part lies far
above the k range of the rows, and <P^2>_N if it lies far below.

The test: hold psi fixed and enlarge the basis (rule HE-E2's `half` ladder at omega 5, 6, 7, all inside one build on
`half` at omega 7). If the functions added between two bases carry the part P_add of P psi, with
|P_add|^2 / N = 2 (c_big - c_small), the model predicts

    k P_big(k) - k P_small(k) = (c_big - c_small) k [1 - (E_add / (E_add + k))^2]     (exact <P^2> in both),

so the step is 0 for k << E_add and (c_big - c_small) k for k >> E_add. From each k the model's E_add follows; if they
agree across k, the model holds. Rows at he_pl1_ver.KS and at k = 10^5, 10^6 (certified 320-bit solves, as in
he_pl1_fast.rows_on).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_cn.py [WORKERS]   (the build and the six bases; about 19 minutes
          on four cores; output in he_pl1_cn_output.txt)
      python helium/checks/w3c/he_pl1_cn.py table       (k P_ver,N with <P^2>_N from main's stored summary, and its steps)
      python helium/checks/w3c/he_pl1_cn.py identities  (the SymPy identities of the spectral form)
      python helium/checks/w3c/he_pl1_cn.py cusp        (psi's nuclear cusp ratio, he_d2.own_b_ratio, at omega_psi 5 to 7)
      python helium/checks/w3c/he_pl1_cn.py tailcheck   (k P_L1,N = k T_A + k T_Q + k P_ver on `half` at omega 7, psi = S(7),
          from the stored rows of runs 24 and 27, against A_1 + B_1/sqrt(k) + (C_1 ln k + D_1)/k)
Every number this file prints is an estimate on a finite basis, except the identities, which are exact.
"""
import contextlib
import io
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
KS = list(hv.KS) + ["100000", "1000000"]
JOBS = [(5, 5), (6, 5), (7, 5), (6, 6), (7, 6), (7, 7)]          # (omega of the basis, omega_psi), ladder `half`
_J = {}


def _job(job):
    import he_pl2_ladder as hl
    omega, om_psi = job
    mp.mp.dps = ea.DPS
    fb = hl.basis(omega, "half", 4, 1, 1)
    idx = [_J["pos"][F._pkey(f)] for f in fb]
    buf = io.StringIO()
    t0 = time.time()
    with contextlib.redirect_stdout(buf):
        out = F.rows_on(om_psi, fb, F.sub(_J["mats"], idx), ks=KS, label=f"half at omega {omega} (sub-matrix)")
        print(f"  ({time.time() - t0:.0f} s for this basis)")
    res = {"N": len(fb), "c": float(((out["bSb"] - flint.arb(mp.nstr(out["p2"], ea.DPS + 5))) / 2).mid()),
           "kP": {k: float((v if k == "0" else flint.arb(k) * v).mid()) for k, v in out["rows"].items()}}
    return job, buf.getvalue(), res


def identities():
    """SymPy, on the spectral form of P_ver (chi = -sum_n |n> P_n / (eps_n + k), eps_n = E_n - E, P_n = <n|P psi>,
    and <P psi|Q_B|m> = sum_n P_n* Q_nm on the ³Pᵒ states):
      (a) per state, -(k^2/2)|chi_n|^2 - k P_n* chi_n - |P_n|^2 / 2 = -(1/2)|P_n|^2 eps_n^2 / (eps_n + k)^2;
      (c) per pair, -2k chi_n* Q_nm chi_m - 2 P_n* Q_nm chi_m = 2 P_n* Q_nm P_m eps_n / ((eps_n + k)(eps_m + k));
      (b) per pair, chi_n* (H_B - <H_B>)_nm chi_m = P_n* (H_B - <H_B>)_nm P_m / ((eps_n + k)(eps_m + k)).
    Each falls off as k^-2 for fixed eps, so the exact P_ver has no 1/k term (no part of A_1; A_1 is all P_pwf's)
    unless the sums over n diverge, which makes the k^-3/2 and ln k / k^2 terms (B_1, C_1, D_1). On a finite basis with
    the exact <P^2>, the part of P psi outside the basis keeps its -(1/2)|P_perp|^2 at every k: the constant c_N.
    Returns the three residuals (all zero) and the k^-2 coefficients."""
    import sympy as sp
    k, e, en, em = sp.symbols("k epsilon epsilon_n epsilon_m", positive=True)
    a = -k ** 2 / (2 * (e + k) ** 2) + k / (e + k) - sp.Rational(1, 2)
    ra = sp.simplify(a + e ** 2 / (2 * (e + k) ** 2))
    chin, chim = -1 / (en + k), -1 / (em + k)                 # chi_n / P_n and chi_m / P_m
    c = -2 * k * chin * chim - 2 * chim
    rc = sp.simplify(c - 2 * en / ((en + k) * (em + k)))
    b = chin * chim
    rb = sp.simplify(b - 1 / ((en + k) * (em + k)))
    lead = {name: sp.limit(expr * k ** 2, k, sp.oo) for name, expr in
            (("a", e ** 2 / (2 * (e + k) ** 2)), ("c", 2 * en / ((en + k) * (em + k))), ("b", b))}
    return {"ra": ra, "rc": rc, "rb": rb, "lead": lead}


def _block(path, start, end_marks=("rows:", "##", "psi S(", "half at", "halfx at", "halfx2 at")):
    """The lines after the last line of the file that starts with `start`, up to the next block."""
    lines = open(os.path.join(HERE, path), encoding="utf-8").read().split("\n")
    s = max(i for i, line in enumerate(lines) if line.startswith(start))
    out = []
    for line in lines[s + 1:]:
        if any(line.startswith(m) for m in end_marks):
            break
        out.append(line)
    return out


def _after(line, tag):
    return mp.mpf(line.split(tag)[1].split()[0])


def tailcheck():
    """k P_L1,N = k T_A,N + k T_Q,N + k P_ver,N on `half` at omega 7, psi = S(7), from the stored rows (run 24's
    he_pl1_a_output.txt, run 27's he_pl1_fast_output.txt), against YPP18's large-k form A_1 + B_1/sqrt(k)
    + (C_1 ln k + D_1)/k: A_1 = A_1's delta psi_A part + its Q part on psi (run 24; P_ver has none, `identities`),
    B_1 and C_1 as printed (appendix A) with run 22's d_0 on psi = S(7) (he_pl1_ops_output.txt). The D_1 that the rows
    imply at each k, D_1(k) = k [k P_L1,N - A_1 - B_1/sqrt(k)] - C_1 ln k, is printed; it is not psi's own D_1, and
    B_1, C_1 are the exact state's, not psi's own. An estimate, for orientation only."""
    mp.mp.dps = 30
    a = _block("he_pl1_a_output.txt", "rows: psi S(7), response R(10; 8) + D5, ³Pᵒ half at omega 7")
    ta, tq, a1a = {}, {}, None
    part = "A"
    for line in a:
        if "Q part" in line:
            part = "Q"
        if "direct -2 <grad dA|grad psi> / N = " in line:
            a1a = _after(line, "direct -2 <grad dA|grad psi> / N = ")
        if line.strip().startswith("k ") and "k T_" in line:
            k = line.split()[1]
            (ta if part == "A" else tq)[k] = _after(line, "k T_A,N = " if part == "A" else "k T_Q,N = ")
    q = _block("he_pl1_a_output.txt", "psi S(7) N_psi 120")
    a1q = next(_after(line, "/ N = ") for line in q if "A1's Q part" in line)
    v = _block("he_pl1_fast_output.txt", "half at omega 7 (sub-matrix of the build)")
    kv = {line.split()[1]: _after(line, "k P_ver,N = ") for line in v if line.strip().startswith("k ")}
    o = _block("he_pl1_ops_output.txt", "omega_psi 7 ", end_marks=("omega_psi",))
    B1 = next(mp.mpf(line.split()[1]) for line in o if line.split() and line.split()[0] == "B1")
    C1 = next(mp.mpf(line.split()[1]) for line in o if line.split() and line.split()[0] == "C1")
    A1 = a1a + a1q
    print("tailcheck: k P_L1,N on half at omega 7, psi = S(7), from the stored rows (estimates)")
    print(f"  A_1 = {mp.nstr(a1a, 12)} (delta psi_A part) + {mp.nstr(a1q, 12)} (Q part) = {mp.nstr(A1, 12)};  "
          f"B_1 = {mp.nstr(B1, 10)}, C_1 = {mp.nstr(C1, 10)} (printed forms, run 22's d_0 on S(7))")
    out = {}
    for k in ("1", "10", "100", "1000", "10000"):
        km = mp.mpf(k)
        kp = ta[k] + tq[k] + kv[k]
        r = kp - A1 - B1 / mp.sqrt(km)
        d1 = km * r - C1 * mp.log(km)
        out[k] = {"kP": kp, "D1": d1}
        print(f"  k {k:>6s}: k T_A = {mp.nstr(ta[k], 10):>14s}  k T_Q = {mp.nstr(tq[k], 10):>14s}  k P_ver = "
              f"{mp.nstr(kv[k], 10):>14s}  k P_L1 = {mp.nstr(kp, 10):>14s}  k P_L1 - A_1 = {mp.nstr(kp - A1, 8):>12s}"
              f"  B_1/sqrt(k) = {mp.nstr(B1 / mp.sqrt(km), 8):>10s}  implied D_1 = {mp.nstr(d1, 6)}")
    return {"A1": A1, "B1": B1, "C1": C1, "rows": out}


def table(path="he_pl1_cn_output.txt"):
    """From main's stored summary: k P_ver,N with the basis's own <P^2>_N, i.e. k (P_ver,N - c), on every (basis, psi),
    and its steps at fixed psi as the basis grows (main's 'd(kP) - dc k')."""
    lines = open(os.path.join(HERE, path), encoding="utf-8").read().split("\n")
    s = max(i for i, line in enumerate(lines) if line.startswith("k P_ver,N on half, psi fixed"))
    rows = {}
    for line in lines[s + 1:]:
        if not line.startswith("  psi S("):
            break
        om_psi, omega = int(line.split("S(")[1].split(")")[0]), int(line.split("basis omega ")[1].split()[0])
        c = float(line.split("c = ")[1].split()[0])
        kp = {p.split(":")[0].strip(): float(p.split(":")[1]) for p in line.split("   ")[1:] if p.strip().startswith("k ")}
        rows[(omega, om_psi)] = {"c": c, "kp": {k.split()[1]: v for k, v in kp.items()}}
    ks = list(next(iter(rows.values()))["kp"])
    print("table: k P_ver,N with <P^2>_N = b^T S^-1 b / N, i.e. k (P_ver,N - c), from main's stored rows (estimates)")
    for (omega, om_psi), r in rows.items():
        print(f"  psi S({om_psi}) basis omega {omega}:  " + "   ".join(
            f"k {k}: {r['kp'][k] - r['c'] * float(k):.9f}" for k in ks))
    out = {}
    for om_psi, small, big in ((5, 5, 6), (5, 6, 7), (6, 6, 7)):
        a, b = rows[(small, om_psi)], rows[(big, om_psi)]
        st = {k: (b["kp"][k] - b["c"] * float(k)) - (a["kp"][k] - a["c"] * float(k)) for k in ks}
        ste = {k: b["kp"][k] - a["kp"][k] for k in ks}
        out[(om_psi, small, big)] = (st, ste)
        print(f"  step psi S({om_psi}), omega {small} -> {big}, with <P^2>_N (with the exact <P^2>):  " + "   ".join(
            f"k {k}: {st[k]: .2e} ({ste[k]: .2e})" for k in ks))
    return rows, out


def e_add(step, dc, k):
    """The model's E_add from one step k P_big - k P_small = dc k [1 - (E / (E + k))^2]; None if outside (0, 1)."""
    f = 1 - step / (dc * k)
    if not 0 < f < 1:
        return None
    s = mp.sqrt(f)
    return k * s / (1 - s)


def main(workers=4):
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    t0 = time.time()
    fb = hl.basis(7, "half", 4, 1, 1)
    pos = {F._pkey(f): m for m, f in enumerate(fb)}
    assert len(pos) == len(fb)
    for omega, _ in JOBS:
        assert all(F._pkey(f) in pos for f in hl.basis(omega, "half", 4, 1, 1)), omega
    print(f"he_pl1_cn: one build on rule HE-E2's half ladder at omega 7, N {len(fb)}; half at omega 5 and 6 lie inside it"
          f" (checked on the primitives)", flush=True)
    mats, tb = F.build(fb, workers)
    print(f"  built in {tb:.0f} s", flush=True)
    _J.update({"pos": pos, "mats": mats})
    with mpc.get_context("fork").Pool(workers) as pool:
        res = {job: (txt, r) for job, txt, r in pool.imap_unordered(_job, JOBS)}
    for job in JOBS:
        print(res[job][0], end="", flush=True)
    R = {job: r for job, (_, r) in res.items()}
    print("\nk P_ver,N on half, psi fixed, basis enlarged (exact <P^2>); c = (1/2)(b^T S^-1 b / N - <P^2>):")
    for om_psi in (5, 6, 7):
        for omega in (5, 6, 7):
            if (omega, om_psi) in R:
                r = R[(omega, om_psi)]
                print(f"  psi S({om_psi}) basis omega {omega} (N {r['N']}): c = {r['c']:.4e}   "
                      + "   ".join(f"k {k}: {r['kP'][k]:.12f}" for k in KS[3:]))
    print("\nsteps at fixed psi: d(kP) = kP_big - kP_small (exact <P^2>), against dc k = (c_big - c_small) k, the step"
          " if E_add << k; d(kP) - dc k is the step with <P^2>_N; E_add from the model where it applies:")
    for om_psi, small, big in ((5, 5, 6), (5, 6, 7), (5, 5, 7), (6, 6, 7)):
        a, b = R[(small, om_psi)], R[(big, om_psi)]
        dc = b["c"] - a["c"]
        print(f"  psi S({om_psi}), omega {small} -> {big}: dc = {dc:.4e}")
        for k in KS[1:]:
            kf = float(k)
            step = b["kP"][k] - a["kP"][k]
            ea_ = e_add(step, dc, kf)
            print(f"    k {k:>7s}: d(kP) = {step: .4e}   dc k = {dc * kf: .4e}   d(kP) - dc k = {step - dc * kf: .4e}"
                  f"   E_add = {('%.3g' % ea_) if ea_ is not None else 'n/a'}")
    print(f"\ntotal {time.time() - t0:.0f} s")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "table":
        table()
    elif len(sys.argv) > 1 and sys.argv[1] == "tailcheck":
        tailcheck()
    elif len(sys.argv) > 1 and sys.argv[1] == "cusp":
        import he_d2
        for om in (5, 6, 7):
            print(f"cusp: psi S({om}): he_d2.own_b_ratio = <d3(r1) (d psi/d r1)^2> / (Z^2 <d3(r1) psi^2>) - 1 = "
                  f"{mp.nstr(he_d2.own_b_ratio(om), 6)}")
    elif len(sys.argv) > 1 and sys.argv[1] == "identities":
        r = identities()
        print(f"identities: residuals (a) {r['ra']}, (c) {r['rc']}, (b) {r['rb']}; k^-2 coefficients (per |P_n|^2, per "
              f"P_n* Q_nm P_m, per P_n* (H_B - <H_B>)_nm P_m): {r['lead']['a']} (with a minus sign), {r['lead']['c']}, "
              f"{r['lead']['b']}")
    else:
        main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
