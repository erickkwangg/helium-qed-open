"""W3c run 106: section 43's route for 2³P, the gap g(Phi) = D1(Phi) - D1,pr(Phi) between a trial state's own D1 and
appendix A's printed D1 on it (section 92), by differences of P_L1's rows between trial states Phi(a) on one response
basis (helium/checks/w3c/NOTES.md section 122). Blind to the lead (section 0). Every number is an estimate on a finite
basis; nothing is compared with the lead's or a published value. No integral over k for a value, no value of E_L1, no
QED number.

Why. Run 105 (section 121) found that rule HE2P-E1 (E_L1 of 2³P, not yet written) must fit P_L1 with appendix A's D1
fixed and needs D1 to about 0.1. Section 92's printed D1 on Phi(7) is about -127.50 under reading (b), but the rows on
a trial state follow its own D1(Phi) = D1,pr(Phi) + g(Phi). For 2³S, section 43 measured g by differences between
S(5), S(6) and S(7) on one basis: g ~ kappa rho with kappa 835 to 1 119 (rho the s-wave cusp error, to about 30 %).
On 2³P's shared states rho(Phi(7)) = -3.92e-5 (section 52), so that scaling gives g(Phi(7)) ~ -0.04, close enough to
0.1 to need a measurement in 2³P itself.

build   one channel basis chan_for(OMEGA_C, steep = he_2p_pwf.LADDERS[LADDER]) in the three even channels: H, S
        (he_2p_channels.channel_matrices) and P_ver's matrices (he_2p_ver.build: HB0's parts, Qm, S) once; delta psi's
        basis fb = phi_basis(OMEGA_C) + steep_set(r4, 3, max_c 1) (he_2p_pwf.rows' default) once; then per trial state
        Phi(a), a in PHIS: its velocity sources b_L (exact rationals times Phi's coefficients), delta psi in forms (B)
        and (A) on fb (he_2p_dpsi.solve), the Q part's vectors (he_2p_pwf.q_vectors), P_ver's q_L (as
        he_2p_verk.channel_data), A1's parts on Phi (he_2p_pwf.a1_direct), <H_B> (he_2p_dpsi.first), T2 on fb in both
        forms (he_2p_t2.k_vector, t2_of) and d = <delta3(r1) + delta3(r2)> (he_2p_xd.delta_entry); at each k >= 100
        plain approximate solves y_L = (H_L - (E - k) S_L)^-1 b_L (no pole deflation is needed there: k0 ~ 0.04), shared
        by the parts: T_u = -2 sgn_u sum_L W_L u_L^T y_L/N (u = B, A delta psi, sgn +1; u = Q, sgn -1), and
        P_ver,N - c_N = sum_L W_L F_L(k)/N - <P^2>/2 - c_N, F_L = y^T G_L(k) y + 2 q^T y + k b^T y (he_2p_verk.plain_F's
        form), c_N = sum_L W_L b^T S^-1 b/(2N) - <P^2>/2 (section 87's (d); with it P_ver uses the basis's own <P^2>_N,
        section 39's choice for 2³S). Rows in he_2p_d1_gap_rows.json. Check: Phi(OMEGA_C) on this basis is the stored
        configuration of he_2p_pwf_rows/r4_w4.json and he_2p_verk_rows/r4_w4.json, whose rows at k = 1e3, 1e4, 1e5 it
        must reproduce.
read    W_a(k) = k [k P_L1(a) - A1(a) - B1(a)/sqrt k - C1(a) ln k/k] per form X (B or A), P_L1 = T_X + T_Q + P_ver,N -
        c_N, A1 = A1_X + A1_Q on Phi(a) directly, B1 = sqrt 2 Z^2 pi d and C1 = Z^3 pi d (he_2p_lnk_refit.constants'
        forms on Phi(a)'s own d), with C1 taken printed or by section 42's cusp model C1(Phi) = C1 [3c/Z - 2(1 + rho)]
        (c/Z - 1 and rho from section 52's table); the difference dW = W_a - W_ref fitted by D + a k + (E + F ln k)/sqrt k
        (section 43's form; a k takes up an offset of kP between the states, and an error in A1) and with G/k or a free
        c ln k added, on windows up to 1e5 and 1e6; dg = dD - dD1,pr, D1,pr(a) = run 76's first-order sum + <H_X> (2<1/r>
        - 4E) + p delta p (b) + T2_X on fb (he_2p_t2.one_row's sum, here with this file's fb for every Phi).

cross   (after the first push) dg(Phi(3)) - dg(Phi(4)) on the omega 4 basis and on the omega 5 basis (there as
        dg(3 - 5) - dg(4 - 5)): if the gap difference belongs to the two states, not to the response basis, they agree.

Nothing imports this file but its test, so it is not in rule HE2P-E3's import closure; no existing file changes.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_d1_gap.py build [OMEGA_C LADDER WORKERS PHIS]   (run 106: 4 r4 3 2,3,4;
      after the first push 5 r4 4 5,4,3 through build(..., ks=the 15 nodes of KS up to 3e4))
      python helium/checks/w3c/he_2p_d1_gap.py read [NAME]
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

ROWS = os.path.join(HERE, "he_2p_d1_gap_rows.json")
KS = ("100", "150", "200", "300", "500", "700", "1000", "1500", "2000", "3000", "5000", "7000", "10000", "20000",
      "30000", "50000", "100000", "300000", "1000000")
PREC = 400
Z = 2
# Section 52's table (he_2p_b2_output.txt): the s-wave cusp of the shared 2³P states, c/Z - 1 and rho, by omega.
CUSP = {2: ("7.55e-4", "1.517e-3"), 3: ("-8.52e-4", "-1.701e-3"), 4: ("2.75e-4", "5.50e-4"), 5: ("-1.07e-4", "-2.14e-4"),
        6: ("3.70e-5", "7.40e-5"), 7: ("-1.96e-5", "-3.92e-5"), 8: ("8.42e-6", "1.68e-5")}


def _a(v):
    import he_2p_dpsi as dp
    return flint.arb(mp.nstr(v, dp.ea.DPS + 5))


def _s(v, d=25):
    return v.mid().str(d, radius=False) if isinstance(v, flint.arb) else mp.nstr(v, d)


def build(omega_c=4, ladder="r4", workers=3, phis=(2, 3, 4), ks=KS, prec=PREC, dladder="r4", deg=3, max_c=1):
    """Rows of P_L1's parts for each trial state Phi(a), a in phis, on one channel basis and one delta psi basis."""
    import he_2p_verd as vd                     # registers the ³Dᵉ channel in he_2p_ver.build
    import he_2p_pwf as pw
    import he_2p_t2 as t2
    import he_2p_xd as xd
    ver, C, dp, hv, hp, ea = vd.ver, vd.C, vd.dp, vd.hv, vd.hp, vd.ea
    mp.mp.dps = ea.DPS
    t0 = time.time()
    dp.hb.install()
    vd.all_terms((1, 2, 3))
    steep = pw.LADDERS[ladder]
    chan = C.chan_for(omega_c, ver.SETS, 0, steep=steep)
    assert ver.SETS == pw.SETS
    fb = dp.phi_basis(omega_c) + dp.steep_set(dladder, deg, max_c=max_c)
    old = flint.ctx.prec
    common, sec = {}, {}
    for L, basis in chan.items():
        t1 = time.time()
        n = len(basis)
        mats = ver.build(basis, workers, L=L)
        H, S = C.channel_matrices(L, basis)
        flint.ctx.prec = prec
        try:
            HB0 = ver._arbm({i: {j: mp.fsum(ver.hb_parts({k: mats[k][i][j] for k in ver.NAMES}).values())
                                 for j in range(n)} for i in range(n)}, n)
            common[L] = {"n": n, "H": flint.arb_mat(H), "S": flint.arb_mat(S), "HB0": HB0,
                         "Qm": ver._arbm(mats["Qm"], n), "Sm": ver._arbm(mats["S"], n)}
        finally:
            flint.ctx.prec = old
        sec[L] = round(time.time() - t1)
        print(f"build omega_c {omega_c} {ladder}: channel {L}, {n} functions, {sec[L]} s", flush=True)
    first = t2.run76_first_order()
    out = {"omega_c": omega_c, "ladder": ladder, "dpsi": f"{dladder}, deg {deg}, max_c {max_c}", "N_dpsi": len(fb),
           "channels": {L: c["n"] for L, c in common.items()}, "prec": prec, "seconds build": sec, "phis": {}}
    W = {L: flint.arb(C.WEIGHTS[L]) for L in chan}
    for a in phis:
        ta = time.time()
        st = dp.State(a)
        vec = st.vec
        X = (vec.V[1], vec.V[2])
        N = hv.vec_dot(X, X)
        E = mp.mpf(dp.fmt(st.E, 45))
        hb_av = mp.mpf(dp.fmt(dp.first(a)["HB"], 45))
        raw = dp.raw_source(fb, st, workers)
        sh = dp.a_shift(fb, st, workers)
        sol = {"B": dp.solve(fb, st, raw), "A": dp.solve(fb, st, raw, [v[1] for v in sh])}
        kk = t2.k_vector(fb, st, workers)
        T2 = {f: t2.t2_of(r, kk) for f, r in sol.items()}
        a1 = pw.a1_direct(st, fb, {f: r["c"] for f, r in sol.items()})
        qv = pw.q_vectors(chan, X, pw.QMON, workers=workers)
        qav = a1["<Q>"]
        ps = t2.PhiSide(vec)
        dsum = (xd.delta_entry(vec, ps, 1) + xd.delta_entry(vec, ps, 2)) / N
        xq = flint.fmpq_mat([[x] for x in st.xq])
        qr = {}
        for L, basis in chan.items():
            if L == "S":
                _, qr[L] = ver.sources(basis, ver.div_phi(vec), workers)
            elif L == "Pe":
                D = ver.curl_phi(vec)
                qr[L] = [2 * vd.integ(hp.prim_fn(p), D, vd.mul(ver.QMON, ver.C2)) for p in basis]
            else:
                _, qr[L] = vd.de_sources(basis, vd.de_source_fns(vec, "vel"))
        t_src = time.time()
        rec = {"N_phi": len(st.basis), "E": mp.nstr(E, 25), "<H_B>": mp.nstr(hb_av, 20), "N": mp.nstr(N, 25),
               "A1 direct": {k: mp.nstr(v, 20) for k, v in a1.items()}, "dsum": mp.nstr(dsum, 25),
               "E1": {f: dp.fmt(r["E1"], 20) for f, r in sol.items()}, "E2": {f: dp.fmt(r["E2"], 20) for f, r in sol.items()},
               "T2": {f: mp.nstr(v, 20) for f, v in T2.items()}}
        fo = first.get(a)
        if fo:
            rec["D1pr"] = {f: mp.nstr(fo["sum"] + mp.mpf(sol[f]["E1"].str(30, radius=False)) * fo["e4fac"] + fo["pdp_b"]
                                      + T2[f], 20) for f in sol}
            rec["first-order sum"], rec["e4fac"], rec["pdp_b"] = (mp.nstr(fo[k], 20) for k in ("sum", "e4fac", "pdp_b"))
        flint.ctx.prec = prec
        try:
            Ea, hb, Na = _a(E), _a(hb_av), _a(N)
            d = {}
            for L, basis in chan.items():
                c = common[L]
                b = flint.arb_mat(C.source_matrix(L, basis, st.basis, "vel") * xq)
                Bv = flint.arb_mat(C.source_matrix(L, basis, fb, "vel"))
                u = {f: Bv * flint.arb_mat([[v] for v in r["c"]]) for f, r in sol.items()}
                u["Q"] = flint.arb_mat([[_a(v)] for v in qv[L]]) - _a(qav) * b
                q = flint.arb_mat([[_a(qr[L][i]) - Ea / 2 * b[i, 0]] for i in range(c["n"])])
                d[L] = {"b": b, "u": u, "q": q, "HBE": c["HB0"] - (Ea * Ea / 2) * c["Sm"] + 2 * Ea * c["Qm"],
                        "QBE": c["Qm"] - (Ea / 2) * c["Sm"]}
            p2 = _a(a1["P2"])
            lim_b, lim = flint.arb(0), {f: flint.arb(0) for f in ("B", "A", "Q")}
            sgn = {"B": 1, "A": 1, "Q": -1}
            for L in chan:
                z = common[L]["S"].solve(d[L]["b"], algorithm="approx")
                lim_b += W[L] * (d[L]["b"].transpose() * z)[0, 0] / Na
                for f in sgn:
                    lim[f] += -2 * sgn[f] * W[L] * (d[L]["u"][f].transpose() * z)[0, 0] / Na
            cN = lim_b / 2 - p2 / 2
            rec["c_N"] = _s(cN, 16)
            rec["limit"] = {f: _s(v, 20) for f, v in lim.items()}
            table = []
            for kstr in ks:
                k = flint.arb(kstr)
                row = {f: flint.arb(0) for f in sgn}
                Fv = flint.arb(0)
                for L in chan:
                    c, e = common[L], d[L]
                    y = (c["H"] - (Ea - k) * c["S"]).solve(e["b"], algorithm="approx")
                    for f in sgn:
                        row[f] += -2 * sgn[f] * W[L] * (e["u"][f].transpose() * y)[0, 0] / Na
                    G = e["HBE"] - (2 * k) * e["QBE"] - (k * k / 2 + hb) * c["Sm"]
                    Fv += W[L] * ((y.transpose() * G * y)[0, 0] + 2 * (e["q"].transpose() * y)[0, 0]
                                  + k * (e["b"].transpose() * y)[0, 0]) / Na
                ent = {"k": kstr, **{f: _s(v, 30) for f, v in row.items()}, "P_ver,N": _s(Fv - p2 / 2, 30),
                       "P_ver,N - c_N": _s(Fv - p2 / 2 - cN, 30)}
                table.append(ent)
            rec["rows"] = table
        finally:
            flint.ctx.prec = old
        rec["seconds"] = {"sources": round(t_src - ta), "rows": round(time.time() - t_src)}
        out["phis"][str(a)] = rec
        print(f"  Phi({a}): N_phi {rec['N_phi']}, E {rec['E'][:16]}, <H_B> {rec['<H_B>'][:14]}, A1 {rec['A1 direct']}, "
              f"limits {rec['limit']}, c_N {rec['c_N']}, T2 {rec['T2']}, D1pr {rec.get('D1pr')}, dsum {rec['dsum'][:14]}; "
              f"seconds {rec['seconds']}", flush=True)
        for ent in table:
            kq = mp.mpf(ent["k"])
            print(f"    k {ent['k']:>8}: k T_B {mp.nstr(kq * mp.mpf(ent['B']), 15):>19}  k T_A {mp.nstr(kq * mp.mpf(ent['A']), 15):>19}"
                  f"  k T_Q {mp.nstr(kq * mp.mpf(ent['Q']), 15):>19}  k (P_ver,N - c_N) {mp.nstr(kq * mp.mpf(ent['P_ver,N - c_N']), 15)}",
                  flush=True)
        name = f"{omega_c} {ladder}"
        stored = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
        stored[name] = out
        with open(ROWS, "w") as fh:
            json.dump(stored, fh, indent=1)
    out["seconds"] = round(time.time() - t0)
    stored = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    stored[f"{omega_c} {ladder}"] = out
    with open(ROWS, "w") as fh:
        json.dump(stored, fh, indent=1)
    print(f"build done: {out['seconds']} s", flush=True)
    return out


# --------------------------------------------------------------------------------------------------------------- read

def stored_paths(omega=4, ladder="r4"):
    """The stored records of Phi(omega)'s own configuration (he_2p_pwf.rows, he_2p_verk.rows), where they exist."""
    out = {"pwf": os.path.join(HERE, "he_2p_pwf_rows", f"{ladder}_w{omega}.json"),
           "ver": os.path.join(HERE, "he_2p_verk_rows", f"{ladder}_w{omega}.json")}
    return {k: v for k, v in out.items() if os.path.exists(v)}
FORMS = {"D+a+EF": lambda k, s, L: [1, k, 1 / s, L / s],                 # section 43's form
         "D+a+EF+G": lambda k, s, L: [1, k, 1 / s, L / s, 1 / k],
         "D+a+EF+c": lambda k, s, L: [1, k, 1 / s, L / s, L],             # a free c ln k: an error in dC1
         "D+a+EF+b": lambda k, s, L: [1, k, 1 / s, L / s, s]}             # a free b sqrt k: an error in dB1
WINDOWS = ((100, 1e4), (300, 1e4), (100, 3e4), (300, 3e4), (100, 1e5), (300, 1e5), (300, 1e6), (1000, 1e6))


def load(name="4 r4"):
    return json.load(open(ROWS))[name]


def check_stored(rec, omega=4, ladder="r4"):
    """Phi(omega) on its own configuration against the stored records: max |relative difference| of T_B, T_A, T_Q and
    of P_ver,N at the stored k they share (1e3, 1e4, 1e5 at omega 4), and of the limits and A1 parts; P_ver only where
    a stored P_ver record exists (run 106: omega 4, not 5)."""
    mp.mp.dps = 40
    paths = stored_paths(omega, ladder)
    pwf = json.load(open(paths["pwf"]))
    ver_ = json.load(open(paths["ver"])) if "ver" in paths else {"rows": []}
    mine = {e["k"]: e for e in rec["phis"][str(omega)]["rows"]}
    out = {}
    for e in pwf["rows"]:
        if e["k"] in mine:
            for f in ("B", "A", "Q"):
                r = abs(mp.mpf(mine[e["k"]][f]) / mp.mpf(e[f]) - 1)
                out[f"T_{f}"] = max(out.get(f"T_{f}", 0), r)
    for e in ver_["rows"]:
        if e["k"] in mine and "P_ver,N" in e:
            r = abs(mp.mpf(mine[e["k"]]["P_ver,N"]) / mp.mpf(e["P_ver,N"]) - 1)
            out["P_ver,N"] = max(out.get("P_ver,N", 0), r)
            out["P_ver,N abs"] = max(out.get("P_ver,N abs", 0), abs(mp.mpf(mine[e["k"]]["P_ver,N"]) - mp.mpf(e["P_ver,N"])))
    ph = rec["phis"][str(omega)]
    for f in ("B", "A", "Q"):
        out[f"limit {f}"] = abs(mp.mpf(ph["limit"][f]) / mp.mpf(pwf["limit"][f]) - 1)
        out[f"A1 {f}"] = abs(mp.mpf(ph["A1 direct"][f]) / mp.mpf(pwf["A1 direct"][f]) - 1)
    if "ver" in paths:
        cst = mp.mpf(ver_["(d) limit c_N = (1/2) sum W b^T S^-1 b/N - <P^2>/2"])
        out["c_N"] = abs(mp.mpf(ph["c_N"]) / cst - 1)
        out["c_N abs"] = abs(mp.mpf(ph["c_N"]) - cst)
    out["shared k"] = sorted((e["k"] for e in pwf["rows"] if e["k"] in mine), key=float)
    return out


def constants(ph, a, c1mode="printed"):
    """(A1, B1, C1) on Phi(a) for the sum: A1 = A1_X + A1_Q is per form, so A1 is returned per form; B1 = sqrt 2 Z^2 pi d,
    C1 = Z^3 pi d with d = <delta3(r1) + delta3(r2)> = dsum/(4 pi) (he_2p_lnk_refit.constants' forms); c1mode "cusp":
    C1 [1 + 3 (c/Z - 1) - 2 rho] (section 42's C1(psi) = C1 [3c/Z - 2(1 + rho)], section 52's c and rho)."""
    d = mp.mpf(ph["dsum"]) / (4 * mp.pi)
    b1 = mp.sqrt(2) * Z ** 2 * mp.pi * d
    c1 = Z ** 3 * mp.pi * d
    if c1mode == "cusp":
        cz, rho = (mp.mpf(v) for v in CUSP[a])
        c1 = c1 * (1 + 3 * cz - 2 * rho)
    a1 = {f: mp.mpf(ph["A1 direct"][f]) + mp.mpf(ph["A1 direct"]["Q"]) for f in ("B", "A")}
    return a1, b1, c1


def w_points(rec, a, form="B", c1mode="printed", use_limit=False):
    """[(k, W(k))], W = k [k P_L1 - A1 - B1/sqrt k - C1 ln k/k], P_L1 = T_form + T_Q + P_ver,N - c_N on Phi(a); with
    use_limit the basis's own limit of P_pwf in place of A1 (then W carries no offset term from A1)."""
    mp.mp.dps = 40
    ph = rec["phis"][str(a)]
    a1, b1, c1 = constants(ph, a, c1mode)
    A1 = mp.mpf(ph["limit"][form]) + mp.mpf(ph["limit"]["Q"]) if use_limit else a1[form]
    pts = []
    for e in ph["rows"]:
        k = mp.mpf(e["k"])
        kp = k * (mp.mpf(e[form]) + mp.mpf(e["Q"]) + mp.mpf(e["P_ver,N - c_N"]))
        pts.append((k, k * (kp - A1 - b1 / mp.sqrt(k) - c1 * mp.log(k) / k)))
    return pts


def fit(pts, form, window):
    """Least squares of y on FORMS[form] over the window: (coefficients, rms)."""
    lo, hi = window
    sel = [(k, y) for k, y in pts if lo <= k <= hi]
    rows = [FORMS[form](k, mp.sqrt(k), mp.log(k)) for k, _ in sel]
    if len(sel) <= len(rows[0]):
        return None, None
    A = mp.matrix(rows)
    b = mp.matrix([y for _, y in sel])
    x, _ = mp.qr_solve(A, b)
    res = [b[i] - sum(A[i, j] * x[j] for j in range(A.cols)) for i in range(A.rows)]
    return [x[j] for j in range(A.cols)], mp.sqrt(mp.fsum(r ** 2 for r in res) / len(res))


def differences(rec, ref=4, form="B", c1mode="cusp", fforms=FORMS, windows=WINDOWS):
    """{a: {(fit form, window): (dD, dg, a, rms)}} for dW = W_a - W_ref; dg = dD - (D1,pr(a) - D1,pr(ref)) in the same
    form (B or A) of delta psi."""
    mp.mp.dps = 40
    wref = dict(w_points(rec, ref, form, c1mode))
    dpr_ref = mp.mpf(rec["phis"][str(ref)]["D1pr"][form])
    out = {}
    for a in sorted(int(x) for x in rec["phis"]):
        if a == ref:
            continue
        wa = w_points(rec, a, form, c1mode)
        dpts = [(k, y - wref[k]) for k, y in wa]
        ddpr = mp.mpf(rec["phis"][str(a)]["D1pr"][form]) - dpr_ref
        res = {}
        for ff in fforms:
            for win in windows:
                x, rms = fit(dpts, ff, win)
                if x is not None:
                    res[(ff, win)] = (x[0], x[0] - ddpr, x[1], rms)
        out[a] = {"dD1pr": ddpr, "fits": res}
    return out


def kappa_table(diffs, ref=4, target=(5, 6, 7, 8)):
    """The kappa rho model (section 43): from each difference's dg, kappa = dg/(rho_a - rho_ref), then g(ref) and the
    predicted g at the target omegas; per (fit form, window)."""
    rr = mp.mpf(CUSP[ref][1])
    out = {}
    for a, d in diffs.items():
        ra = mp.mpf(CUSP[a][1])
        for key, (dD, dg, _, rms) in d["fits"].items():
            kap = dg / (ra - rr)
            out.setdefault(key, {})[a] = (kap, kap * rr, {t: kap * mp.mpf(CUSP[t][1]) for t in target})
    return out


STABLE = ("D+a+EF", "D+a+EF+G")                      # the forms whose fits hold on the short windows (read's output)
SHORT = ((100, 1e4), (300, 1e4), (100, 3e4), (300, 3e4))   # the windows below r4's reach (rms 0.002 to 0.026)


def summary(rec, ref=4, fforms=STABLE, windows=SHORT):
    """Per form X and C1 mode: the range of dg for each Phi(a) over the stable fit forms and short windows, and the range
    of kappa = dg/(rho_a - rho_ref) and of kappa rho at omega 7 and 8."""
    out = {}
    for form in ("B", "A"):
        for c1mode in ("cusp", "printed"):
            diffs = differences(rec, ref, form, c1mode, {f: FORMS[f] for f in fforms}, windows)
            rr = mp.mpf(CUSP[ref][1])
            res = {}
            for a, d in diffs.items():
                dgs = [v[1] for v in d["fits"].values()]
                kap = [g_ / (mp.mpf(CUSP[a][1]) - rr) for g_ in dgs]
                res[a] = {"dg": (min(dgs), max(dgs)), "kappa": (min(kap), max(kap)),
                          "g7": sorted(k_ * mp.mpf(CUSP[7][1]) for k_ in (min(kap), max(kap))),
                          "g8": sorted(k_ * mp.mpf(CUSP[8][1]) for k_ in (min(kap), max(kap)))}
            out[(form, c1mode)] = res
    return out


def cross(rec_a, rec_b, pair=(3, 4), form="B", c1mode="cusp", fforms=STABLE, windows=SHORT):
    """dg(Phi(i)) - dg(Phi(j)) for pair (i, j) on two response bases: on rec_a against its own reference, as
    dg(i - ref) - dg(j - ref) (or dg(i - j) if j is the reference), and the same on rec_b; per (fit form, window). If the
    gap difference belongs to the two states and not to the response basis, the two agree."""
    out = {}
    for rec in (rec_a, rec_b):
        ref = rec["omega_c"]
        d = differences(rec, ref, form, c1mode, {f: FORMS[f] for f in fforms}, windows)
        i, j = pair
        vals = {}
        for key in d[i]["fits"]:
            gi = d[i]["fits"][key][1]
            gj = mp.mpf(0) if j == ref else d[j]["fits"][key][1]
            vals[key] = gi - gj
        out[f"{ref} {rec['ladder']}"] = vals
    return out


def read(name="4 r4"):
    mp.mp.dps = 40
    rec = load(name)
    ref = rec["omega_c"]
    print(f"read {name}: channels {rec['channels']}, delta psi N {rec['N_dpsi']} ({rec['dpsi']}), Phi {sorted(rec['phis'])}; "
          f"build seconds {rec['seconds build']}")
    paths = stored_paths(ref, rec["ladder"])
    chk = check_stored(rec, ref, rec["ladder"]) if str(ref) in rec["phis"] and "pwf" in paths else {}
    if chk:
        print(f"check: Phi({ref}) on chan_for({ref}, {rec['ladder']}) against the stored records "
              f"{', '.join(os.path.relpath(v, HERE) for v in paths.values())}, max |relative difference| (at k "
              f"{', '.join(chk['shared k'])}): " + ", ".join(f"{k} {mp.nstr(v, 3)}" for k, v in chk.items() if k != "shared k"))
    for a in sorted(rec["phis"], key=int):
        ph = rec["phis"][a]
        a1, b1, c1 = constants(ph, int(a))
        _, _, c1c = constants(ph, int(a), "cusp")
        print(f"Phi({a}): N_phi {ph['N_phi']}, E {ph['E'][:18]}; A1 (B) {mp.nstr(a1['B'], 12)}, (A) {mp.nstr(a1['A'], 12)}; "
              f"basis limit of P_pwf (B) {mp.nstr(mp.mpf(ph['limit']['B']) + mp.mpf(ph['limit']['Q']), 12)}; c_N {ph['c_N']}; "
              f"B1 {mp.nstr(b1, 12)}, C1 printed {mp.nstr(c1, 12)}, by the cusp model {mp.nstr(c1c, 12)}; "
              f"T2 (B) {ph['T2']['B'][:14]}, (A) {ph['T2']['A'][:14]}; D1,pr (b): (B) {ph['D1pr']['B'][:14]}, (A) {ph['D1pr']['A'][:14]}")
    for form in ("B", "A"):
        for c1mode in ("cusp", "printed"):
            kmax = max(mp.mpf(e["k"]) for e in rec["phis"][str(ref)]["rows"])
            wins = tuple(w for w in WINDOWS if w[1] <= kmax)          # run 106's omega 5 rows stop at 3e4
            diffs = differences(rec, ref, form, c1mode, FORMS, wins)
            for a, d in diffs.items():
                print(f"form ({form}), C1 {c1mode}: dW = W(Phi({a})) - W(Phi({ref})); dD1,pr = {mp.nstr(d['dD1pr'], 8)}")
                for ff in FORMS:
                    line = []
                    for win in wins:
                        v = d["fits"].get((ff, win))
                        if v:
                            line.append(f"({win[0]:g}, {win[1]:g}) dD {mp.nstr(v[0], 6)} dg {mp.nstr(v[1], 5)} "
                                        f"a {mp.nstr(v[2], 3)} rms {mp.nstr(v[3], 2)}")
                    print(f"   {ff:>9}: " + "; ".join(line))
            if c1mode == "cusp":
                kt = kappa_table(diffs, ref)
                for key in (("D+a+EF", (100, 1e4)), ("D+a+EF", (300, 1e4)), ("D+a+EF", (100, 1e5)),
                            ("D+a+EF+G", (100, 1e5)), ("D+a+EF+c", (100, 1e5))):
                    if key in kt:
                        print(f"   kappa rho, {key[0]} on ({key[1][0]:g}, {key[1][1]:g}): " + "; ".join(
                            f"from Phi({a}): kappa {mp.nstr(k_, 5)}, g(Phi({ref})) {mp.nstr(g4, 4)}, g(Phi(7)) "
                            f"{mp.nstr(gt[7], 3)}, g(Phi(8)) {mp.nstr(gt[8], 3)}" for a, (k_, g4, gt) in kt[key].items()))
    print(f"summary: ranges over the fit forms {', '.join(STABLE)} and the windows "
          f"{', '.join(f'({w[0]:g}, {w[1]:g})' for w in SHORT)}; kappa = dg/(rho_a - rho_{ref}), g(Phi(7)) and g(Phi(8)) = kappa rho")
    for (form, c1mode), res in summary(rec, ref).items():
        print(f"   form ({form}), C1 {c1mode}: " + "; ".join(
            f"Phi({a}) - Phi({ref}): dg {mp.nstr(r['dg'][0], 4)} to {mp.nstr(r['dg'][1], 4)}, kappa {mp.nstr(r['kappa'][0], 4)} "
            f"to {mp.nstr(r['kappa'][1], 4)}, g(Phi(7)) {mp.nstr(r['g7'][0], 3)} to {mp.nstr(r['g7'][1], 3)}, g(Phi(8)) "
            f"{mp.nstr(r['g8'][0], 3)} to {mp.nstr(r['g8'][1], 3)}" for a, r in res.items()))
    if ref != 4 and os.path.exists(ROWS) and "4 r4" in json.load(open(ROWS)) and {"3", "4"} <= set(rec["phis"]):
        for form in ("B", "A"):
            for c1mode in ("cusp", "printed"):
                cr = cross(load("4 r4"), rec, (3, 4), form, c1mode)
                print(f"   cross, form ({form}), C1 {c1mode}: dg(Phi(3)) - dg(Phi(4)) on " + "; on ".join(
                    f"{nm}: {mp.nstr(min(v.values()), 4)} to {mp.nstr(max(v.values()), 4)}" for nm, v in cr.items()))
    if "c_N abs" in chk:
        print(f"   (the check's P_ver,N and c_N differences are absolute {mp.nstr(chk['P_ver,N abs'], 3)} and "
              f"{mp.nstr(chk['c_N abs'], 3)}: a constant, as in the omega 2 smoke test)")


if __name__ == "__main__":
    args = sys.argv[1:]
    cmd = args[0] if args else "read"
    if cmd == "build":
        om = int(args[1]) if len(args) > 1 else 4
        lad = args[2] if len(args) > 2 else "r4"
        w = int(args[3]) if len(args) > 3 else 3
        ph = tuple(int(x) for x in args[4].split(",")) if len(args) > 4 else (2, 3, 4)
        build(om, lad, w, ph)
    elif cmd == "read":
        read(args[1] if len(args) > 1 else "4 r4")
    else:
        raise SystemExit(__doc__)
