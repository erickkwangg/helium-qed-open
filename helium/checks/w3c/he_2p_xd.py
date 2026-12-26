"""W3c (blind checker), run 80: the rows' D-type term of P_pwf's delta psi part for helium 2³P from matrix elements of
delta psi with Phi alone, by run 79's operator step (section 94), against run 78's fitted change from the p-steep
functions (section 93) (NOTES.md section 96). Blind to the lead (section 0). Every helium number here is an estimate on
finite bases; the checks compare two routes to one exact quantity. No integral over k, no value of E_L1, no QED number.

The rows (he_2p_pwf_ps): T_d(k) = -2 <P dpsi|(H - E + k)^-1|P Phi>/N with P = grad1 + grad2, so k T_d -> A1's delta psi
part -2 <P dpsi|P Phi>/N = 2 <dpsi|lap_P Phi>/N and, for a complete channel basis, the next term is D/k with

    D = (2/N) <P dpsi|(H - E) P Phi>.

For any Phi (not only an eigenstate), [H, P] = -(P V), so (H - E) P Phi = P R - (P V) Phi with R = (H - E) Phi; by
parts, with P V = Z (r1/r1^3 + r2/r2^3) and P^2 V = 4 pi Z [delta3(r1) + delta3(r2)] (P (1/r12) = 0):

    D = -T2 + X + Delta + F_H,
    T2    = -(2Z/N) <dpsi|(K1 + K2) Phi>,                  K_a = (r_a/r_a^3) . grad_a   (run 77's T2, he_2p_t2.k_entry)
    X     =  (2Z/N) <dpsi|[(r1/r1^3) . grad2 + (r2/r2^3) . grad1] Phi>                    (the cross term)
    Delta =  (2Z/N) <dpsi Phi 4 pi [delta3(r1) + delta3(r2)]>                               (the nucleus term)
    F_H   =  (2/N) <P dpsi|P R> = -(2/N) <lap_P dpsi|R>                                     (Phi's own residual)

Each is linear in delta psi, so a change eps of delta psi moves D by -dT2 + dX + dDelta + dF_H. Run 79 (section 94)
derived the first three for an exact Phi; F_H vanishes then.

X by an exact identity. (r1/r1^3) . grad2 = -[grad1, 1/r1] . grad2 = r1^-1 (grad1 . grad2) - (grad1 . grad2) r1^-1, so
moving grad1 and grad2 by parts (no surface terms: the integrands go as r1^-1 at worst),

    <F|(r1/r1^3) . grad2 Phi> = Int r1^-1 grad1 F . grad2 Phi - Int r1^-1 grad2 F . grad1 Phi,

two of he_pl1_ver.grad_form's sums (the form the Breit term uses, here with the weight 1/r1); electron 2's term the same
with 1 and 2 swapped. `x_direct` checks it by he_own_d's finite-part quadrature of the operator written out:
(r1/r1^3) . grad2 (x1^j V1 + x2^j V2) = x1^j [C(V1) + V2/r1^3] + x2^j C(V2), C(f) = [(r1^2 + r2^2 - r^2)/(2 r1^3 r2)] d2 f
+ [(r2^2 - r1^2 - r^2)/(2 r1^3 r)] dr f.

Delta, over pi^2, is 16 m4(b, v) at each nucleus (he_2p_t2.k_entry's delta term). F_H uses R = x1 R1 + x2 R2,
R_a = -(1/2)(lap1 + lap2) Phi_a + (V - E) Phi_a, checked by <F|R> = 0 on Phi's own basis (Galerkin) and <Phi|R> = 0.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_xd.py check [OMEGA]        (the checks; small bases)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_xd.py rows OMEGA [WORKERS]   (the four delta psi of run 78 at
          OMEGA: run 69's set and with psteep_set(r4, 3), forms (B) and (A); rows in he_2p_xd_rows.json, output
          he_2p_xd_output.txt)
"""
import json
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_dpsi as dp  # noqa: E402  (sets the paths to R3c's code and helium/wavefunctions)
import he_2p_d2 as d2  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_ps as pps  # noqa: E402
import he_2p_t2 as t2  # noqa: E402
import he_own_d as OD  # noqa: E402

hv, hp, ea = dp.hv, dp.hp, dp.ea
Q = flint.fmpq
Z = dp.Z
ROWS = os.path.join(HERE, "he_2p_xd_rows.json")
HALF_NEG = {(0, 0, 0): Q(-1, 2)}
C2A = {(-1, -1, 0): Q(1, 2), (-3, 1, 0): Q(1, 2), (-3, -1, 2): Q(-1, 2)}      # (r1 . r2)/(r1^3 r2)
C2B = {(-3, 2, -1): Q(1, 2), (-1, 0, -1): Q(-1, 2), (-3, 0, 1): Q(-1, 2)}     # r1 . (r2 - r1)/(r1^3 r)
INV3 = {(-3, 0, 0): Q(1)}

# Run 78's fitted change of the rows' D-type term (section 93's table, form (B), window (100, 1e5), channel ladder r2)
# and section 92's change of T2 (he_2p_t2_ladder_rows.json minus he_2p_t2_rows.json, form (B)): W3c's own numbers.
FIT_D = {4: "-0.0227", 5: "-0.0182", 6: "-0.0157"}


def x_entry(F, vec, e=1):
    """<F|(r_e/r_e^3) . grad_f Phi>/pi^2 (f the other electron) by the identity, for Vecs F and Phi."""
    f = 3 - e
    w = t2.W_INV[e]
    return hv.grad_form(F, e, vec, f, w) - hv.grad_form(F, f, vec, e, w)


def x_direct(F, vec, **kw):
    """<F|(r1/r1^3) . grad2 Phi>/pi^2 by the direct finite-part quadrature, and the singular coefficients (over pi^2)."""
    V1, V2 = vec.V[1], vec.V[2]
    U1 = hp.fadd(hp.fadd(hp.fmulmono(hp.fd2(V1), C2A), hp.fmulmono(hp.fdr(V1), C2B)), hp.fmulmono(V2, INV3))
    U2 = hp.fadd(hp.fmulmono(hp.fd2(V2), C2A), hp.fmulmono(hp.fdr(V2), C2B))
    S = OD.dot((F.V[1], F.V[2]), (hp.clean(U1), hp.clean(U2)))
    v, c2, c1, _ = OD.fp_integral(S, **kw)
    return v / math.pi ** 2, c2 / math.pi ** 2, c1 / math.pi ** 2


def delta_entry(F, ps, e=1):
    """<F Phi 4 pi delta3(r_e)>/pi^2 = 16 m4(b, v), b and v the components that survive at r_e = 0."""
    b = t2.at_zero(F.V[2] if e == 1 else F.V[1], e)
    return 16 * hp._mpf(d2._m(4, b, ps.at0[e]))


def residual(st, ps):
    """R = (H - E) Phi = x1 R1 + x2 R2 as a pair of exact function dicts."""
    (L1, L2), (M1, M2) = ps.lap[1], ps.lap[2]
    vme = {(-1, 0, 0): Q(-Z), (0, -1, 0): Q(-Z), (0, 0, -1): Q(1), (0, 0, 0): -st.Eq}
    R1 = hp.fadd(hp.fmulmono(hp.fadd(L1, M1), HALF_NEG), hp.fmulmono(ps.phi[0], vme))
    R2 = hp.fadd(hp.fmulmono(hp.fadd(L2, M2), HALF_NEG), hp.fmulmono(ps.phi[1], vme))
    return hp.clean(R1), hp.clean(R2)


class Side:
    """Phi's side of every matrix element: the state, its Laplacians and values at the nuclei, R, lap_P Phi and N."""

    def __init__(self, omega):
        mp.mp.dps = ea.DPS
        dp.hb.install()
        self.st = dp.State(omega)
        self.ps = t2.PhiSide(self.st.vec)
        self.R = residual(self.st, self.ps)
        self.lapP = pw.lap_P_vec(self.st.vec)
        X = (self.st.vec.V[1], self.st.vec.V[2])
        self.N = hv.vec_dot(X, X)


def parts(F, side, both=True):
    """T2, X, Delta, F_H and D = -T2 + X + Delta + F_H for a Vec F (delta psi or a change of it), with A1's delta psi
    part 2 <F|lap_P Phi>/N; with both, the electron-2 forms of k, x and the delta term separately (they must agree)."""
    mp.mp.dps = ea.DPS
    ps, N = side.ps, side.N
    k1 = t2.k_entry(F, ps, 1)
    x1 = x_entry(F, side.st.vec, 1)
    d1 = delta_entry(F, ps, 1)
    if both:
        k2, x2, dd2 = t2.k_entry(F, ps, 2), x_entry(F, side.st.vec, 2), delta_entry(F, ps, 2)
    else:
        k2, x2, dd2 = k1, x1, d1
    fh = hv.vec_dot(pw.lap_P_vec(F), side.R)
    out = {"T2": -2 * Z * (k1 + k2) / N, "X": 2 * Z * (x1 + x2) / N, "Delta": 2 * Z * (d1 + dd2) / N,
           "F_H": -2 * fh / N, "A1": 2 * hv.vec_dot((F.V[1], F.V[2]), side.lapP) / N}
    out["D"] = -out["T2"] + out["X"] + out["Delta"] + out["F_H"]
    out["sym"] = {"k": (k2 - k1) / N, "x": (x2 - x1) / N, "delta": (dd2 - d1) / N}
    return out


def check(omega=2, n_sample=3, seed=80):
    """x_entry against the direct quadrature and its electron-2 form, the delta term's two forms, on functions of
    Phi's basis, of run 69's s-steep ladder and of the p-steep set (kappa 8 and 32 only, where the double-precision
    quadrature is accurate); <F|R> on Phi's own basis and <Phi|R>."""
    mp.mp.dps = ea.DPS
    side = Side(omega)
    st = side.st
    nphi = len(dp.phi_basis(omega))
    fb0, extra = pps.response_sets(omega)
    rng = random.Random(seed)
    steep_lo = [i for i in range(nphi, len(fb0)) if str(fb0[i].beta) in ("8", "32")]
    p_lo = [f for f in extra if str(f.alpha) in ("8", "32")]
    sample = ([fb0[i] for i in rng.sample(range(nphi), n_sample)] + [fb0[i] for i in rng.sample(steep_lo, n_sample)]
              + rng.sample(p_lo, n_sample))
    out = {"omega": omega, "pairs": []}
    for prim in sample:
        F = hv.basis_vec(prim)
        xe1 = x_entry(F, st.vec, 1)
        xe2 = x_entry(F, st.vec, 2)
        xd, c2, c1 = x_direct(F, st.vec)
        de1, de2 = delta_entry(F, side.ps, 1), delta_entry(F, side.ps, 2)
        out["pairs"].append(dict(prim=dp.key(prim), x1=xe1, x2=xe2, xd=xd, c2=c2, c1=c1, d1=de1, d2=de2))
    gal = []
    for prim in dp.phi_basis(omega)[:: max(1, nphi // 8)]:
        F = hv.basis_vec(prim)
        X = (F.V[1], F.V[2])
        gal.append(hv.vec_dot(X, side.R) / mp.sqrt(hv.vec_dot(X, X) * side.N))
    out["galerkin"] = gal
    X = (st.vec.V[1], st.vec.V[2])
    out["phi_R"] = hv.vec_dot(X, side.R) / side.N
    out["phi_x"] = x_entry(st.vec, st.vec, 1) / side.N
    return out


def rows(omega, workers=2, path=ROWS):
    """The four delta psi of run 78 (he_2p_pwf_ps.rows: run 69's set "0" and with psteep_set(r4, 3) "p", forms (B) and
    (A)) on Phi(omega), the parts of D for each and for the two changes p - 0; a dict of strings (20 digits)."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    side = Side(omega)
    st = side.st
    fb0, extra = pps.response_sets(omega)
    fb = fb0 + extra
    n0, n = len(fb0), len(fb)
    raw = dp.raw_source(fb, st, workers)
    sh = dp.a_shift(fb, st, workers)
    sol = {}
    for tag, m in (("0", n0), ("p", n)):
        sol["B" + tag] = dp.solve(fb[:m], st, raw[:m])
        sol["A" + tag] = dp.solve(fb[:m], st, raw[:m], [v[1] for v in sh[:m]])
    coef = {k: list(r["c"]) + [flint.arb(0)] * (n - r["n"]) for k, r in sol.items()}
    t1 = time.time()
    res = {}
    for k in ("B0", "Bp", "A0", "Ap"):
        res[k] = parts(hv.Vec(*dp.vec_of(fb, coef[k])), side)
        res[k]["E2"] = dp.fmt(sol[k]["E2"], 20)
    old = flint.ctx.prec
    flint.ctx.prec = dp.PREC                  # the solve's precision: at flint's default 53 bits the difference of
    try:                                      # two coefficients ~1e4 would carry ~1e-12 (run 80's first rows did)
        diffs = {form: [cp - c0 for cp, c0 in zip(coef[form + "p"], coef[form + "0"])] for form in ("B", "A")}
    finally:
        flint.ctx.prec = old
    for form in ("B", "A"):
        res["d" + form] = parts(hv.Vec(*dp.vec_of(fb, diffs[form])), side, both=False)
    t2_ = time.time()
    rec = {"omega": omega, "N_dpsi": {"0": n0, "p": n}, "seconds": {"dpsi": round(t1 - t0), "parts": round(t2_ - t1)}}
    for k, v in res.items():
        rec[k] = {q: (mp.nstr(x, 20) if not isinstance(x, (dict, str)) else
                      ({s: mp.nstr(y, 3) for s, y in x.items()} if isinstance(x, dict) else x)) for q, x in v.items()}
    stored = json.load(open(path)) if os.path.exists(path) else {}        # read again: other jobs may have written
    stored[str(omega)] = rec
    with open(path, "w") as fh:
        json.dump(stored, fh, indent=1)
    return rec, res


def rung_study(omega, workers=2):
    """T2, X, Delta, F_H and D of delta psi (form (B)) on prefixes of run 69's s-steep ladder (no p-steep functions),
    then with the p-steep rungs added one at a time on top of the whole s-steep ladder: which rungs the parts' values
    and the p-steep change come from (estimates on finite bases)."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    side = Side(omega)
    st = side.st
    fb0, extra = pps.response_sets(omega)
    fb = fb0 + extra
    nphi = len(dp.phi_basis(omega))
    raw = dp.raw_source(fb, st, workers)
    ladder = dp.LADDERS[pps.DLADDER]
    per_s = (len(fb0) - nphi) // len(ladder)
    per_p = len(extra) // len(dp.LADDERS[pps.PLADDER])
    plan = [("s", r, nphi + r * per_s) for r in range(len(ladder) + 1)]
    plan += [("p", r, len(fb0) + r * per_p) for r in range(1, len(dp.LADDERS[pps.PLADDER]) + 1)]
    out = []
    for kind, r, n in plan:
        sol = dp.solve(fb[:n], st, raw[:n])
        x = parts(hv.Vec(*dp.vec_of(fb[:n], sol["c"])), side, both=False)
        top = (ladder[r - 1] if r else "none") if kind == "s" else dp.LADDERS[pps.PLADDER][r - 1]
        out.append(dict(kind=kind, rungs=r, top=top, n=n, **{q: x[q] for q in ("T2", "X", "Delta", "F_H", "D", "A1")}))
        print(f"   {kind}-steep rungs {r} (top kappa {top}), N {n}: T2 {mp.nstr(x['T2'], 12)}, X {mp.nstr(x['X'], 10)}, "
              f"Delta {mp.nstr(x['Delta'], 12)}, F_H {mp.nstr(x['F_H'], 10)}, D {mp.nstr(x['D'], 12)}, A1 "
              f"{mp.nstr(x['A1'], 12)} ({time.time() - t0:.0f} s)", flush=True)
    return out


def single_rows(omega, prims, ladder="r2", ks=pps.KS_DENSE):
    """For single basis functions F (in place of delta psi), the rows T_F(k) = -2 <P F|(H - E + k)^-1|P Phi>/N on
    he_2p_pwf_ps's channel basis (the same code: velocity sources, the 2³S pole of the ³S channel split off and added
    back) and the matrix-element parts of D; then W(k) = k [k T_F - A1_F] fitted by section 43's form on the windows of
    he_2p_pwf_ps_fit, against D = -T2 + X + Delta + F_H. A test of the operator step in helium (estimates)."""
    import he_2p_channels as C
    import he_2p_pk as pk
    import he_2p_pwf_ps_fit as pf
    mp.mp.dps = ea.DPS
    t0 = time.time()
    side = Side(omega)
    mat = {dp.key(p): parts(hv.basis_vec(p), side, both=False) for p in prims}
    t1 = time.time()
    steep = pw.LADDERS[ladder]
    ch = pk.Channels(omega, prec=pw.PREC, steep=steep)
    chan = C.chan_for(omega, pw.SETS, 0, steep=steep)
    keys = [str(dp.key(p)) for p in prims]
    coef = {k: [flint.arb(1 if i == j else 0) for i in range(len(prims))] for j, k in enumerate(keys)}
    out = {"omega": omega, "ladder": ladder, "channels": {L: len(b) for L, b in chan.items()}, "functions": {}}
    with ch._ctx():
        N = ch.N
        src = {}
        for L, basis in chan.items():
            Bv = flint.arb_mat(C.source_matrix(L, basis, prims, "vel"))
            src[L] = {k: Bv * flint.arb_mat([[v] for v in c]) for k, c in coef.items()}
        d = ch.data["S"]
        WS = flint.arb(C.WEIGHTS["S"])
        s_dot = {k: (d["s"].transpose() * src["S"][k])[0, 0] for k in keys}
        perp = {k: src["S"][k] - d["Ss"] * s_dot[k] for k in keys}
        resid = {k: 2 * WS * s_dot[k] * d["c"] / N for k in keys}
        lim = {k: flint.arb(0) for k in keys}
        for L in chan:
            e = ch.data[L]
            y = e["S"].solve(e["b"], algorithm="approx")
            for k in keys:
                lim[k] += -2 * flint.arb(C.WEIGHTS[L]) * (src[L][k].transpose() * y)[0, 0] / N
        rows_ = {k: [] for k in keys}
        for kstr in ks:
            kk = flint.arb(kstr)
            M = d["H"] - (ch.E - kk) * d["S"] + d["Ss"] * d["Ss"].transpose()
            y = M.solve(d["bperp"], algorithm="approx")
            row = {k_: resid[k_] / (ch.k0 - kk) - 2 * WS * (perp[k_].transpose() * y)[0, 0] / N for k_ in keys}
            for L in ("Pe", "De"):
                e = ch.data[L]
                y = (e["H"] - (ch.E - kk) * e["S"]).solve(e["b"], algorithm="approx")
                for k_ in keys:
                    row[k_] += -2 * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
            for k_ in keys:
                rows_[k_].append((kstr, mp.mpf(row[k_].mid().str(30, radius=False))))
    form = pf.FORMS["D + a k + (E + F ln k)/sqrt k"]
    for p, k_ in zip(prims, keys):
        m = mat[dp.key(p)]
        a1 = m["A1"]
        pts = [(mp.mpf(ks_), mp.mpf(ks_) * (mp.mpf(ks_) * t - a1)) for ks_, t in rows_[k_] if mp.mpf(ks_) >= 50]
        fits = {}
        for lo, hi in pf.WINDOWS:
            sel = [(kv, w) for kv, w in pts if lo <= kv <= hi]
            c, res = pf.fit(sel, form)
            fits[f"({lo}, {hi})"] = dict(D=mp.nstr(c[0], 10), a=mp.nstr(c[1], 6), res=mp.nstr(res, 2))
        gap = mp.mpf(lim[k_].mid().str(30, radius=False)) - a1
        out["functions"][k_] = dict(parts={q: mp.nstr(m[q], 16) for q in ("T2", "X", "Delta", "F_H", "D", "A1")},
                                    basis_gap=mp.nstr(gap, 6), fits=fits,
                                    W={ks_: mp.nstr(w, 10) for ks_, w in [(str(int(kv)), w) for kv, w in pts]})
        print(f"   F {k_}: D = -T2 + X + Delta + F_H = {mp.nstr(-m['T2'], 10)} + {mp.nstr(m['X'], 10)} + "
              f"{mp.nstr(m['Delta'], 10)} + {mp.nstr(m['F_H'], 10)} = {mp.nstr(m['D'], 10)}; A1 {mp.nstr(a1, 12)}, basis "
              f"gap {mp.nstr(gap, 4)}; rows' fit D (a) by window: "
              + "; ".join(f"{w} {v['D']} ({v['a']}, res {v['res']})" for w, v in fits.items()), flush=True)
    out["seconds"] = dict(parts=round(t1 - t0), rows=round(time.time() - t1))
    return out


def product_check(kappas=("2", "8", "32", "128", "512")):
    """X, the change of T2 and Delta by this file's code on the non-interacting 1s2p ³P state at Z = 2,
    Phi_m = s(1) p_m(2) - p_m(1) s(2) (s = e^(-2r), p_m = x_m e^(-r)), for eps_m = s(1) e_m(2) - e_m(1) s(2) with
    e_m = x_m h, h = e^(-kappa r) - c e^(-r), c = (2/(kappa + 1))^5 so that <e|p> = 0, against run 79's closed forms
    (hyd_2p_dphi_basis.product_x): X = -(8 Z^4/I4)[I2 J2 - (Z/3) I1 J1] and dT2 = dT1 = -2Z Int r h (f + r f') / I4
    with f = e^(-r), I4 = 24/Z^5, I1 = 4/(9 Z^2), J2 = 32/(81 Z^3), I2 = Int r h e^(-Zr), J1 = Int r^3 h e^(-Zr);
    Delta = 0 there (<e|p> = 0). Exact rationals on the right; this file's integrals at mp.mp.dps on the left."""
    mp.mp.dps = ea.DPS
    one, two = Q(1), Q(2)
    phi = hv.Vec({(one, two): {(0, 0, 0): Q(-1)}}, {(two, one): {(0, 0, 0): one}})
    ps = t2.PhiSide(phi)
    N = hv.vec_dot((phi.V[1], phi.V[2]), (phi.V[1], phi.V[2]))
    zz = Q(Z)
    I4, I1, J2 = Q(24) / zz ** 5, Q(4, 9) / zz ** 2, Q(32, 81) / zz ** 3
    out = []
    for ks in kappas:
        kap = Q(ks)
        c = (two / (kap + 1)) ** 5
        eps = hv.Vec({(kap, two): {(0, 0, 0): Q(-1)}, (one, two): {(0, 0, 0): c}},
                     {(two, kap): {(0, 0, 0): one}, (two, one): {(0, 0, 0): -c}})
        x = 2 * Z * (x_entry(eps, phi, 1) + x_entry(eps, phi, 2)) / N
        t = -2 * Z * (t2.k_entry(eps, ps, 1) + t2.k_entry(eps, ps, 2)) / N
        dl = 2 * Z * (delta_entry(eps, ps, 1) + delta_entry(eps, ps, 2)) / N
        I2 = 1 / (kap + zz) ** 2 - c / (zz + zz / 2) ** 2
        J1 = 6 / (kap + zz) ** 4 - 6 * c / (zz + zz / 2) ** 4
        x79 = -8 * zz ** 4 / I4 * (I2 * J2 - zz / 3 * I1 * J1)
        t79 = -2 * zz * (1 / (kap + 1) ** 2 - 2 / (kap + 1) ** 3) / I4     # Int r h (1 - r) e^(-r); c's part is 0
        out.append(dict(kappa=ks, X=x, X79=x79, T2=t, T79=t79, Delta=dl))
    return out


def lnk_fits(names=("r2_w4_dense", "half_w4_dense", "r2_w5_dense", "r2_w6_dense"), keys=("B0", "Bp", "A0", "Ap")):
    """Run 78's stored rows of the delta psi part itself (not their change): W(k) = k [k T_d - A1] on the windows of
    he_2p_pwf_ps_fit, by section 43's form D + a k + (E + F ln k)/sqrt k and with a term c ln k added. If delta psi goes
    as -(Z^2/2) ln r_a Phi at each nucleus (Dirac's r^(gamma - 1) at order alpha^2), the rows' D grows as
    Z^3 4 pi <delta3(r1) + delta3(r2)> ln kappa with the steep ladder's top and the rows carry
    c = (Z^3/2) 4 pi <delta3(r1) + delta3(r2)> ln k / k^2 (estimates)."""
    import he_2p_pwf_ps_fit as pf
    mp.mp.dps = 30
    with_log = [lambda k: 1, lambda k: k, lambda k: mp.log(k), lambda k: 1 / mp.sqrt(k), lambda k: mp.log(k) / mp.sqrt(k)]
    out = {}
    for name in names:
        r = pf.load(name)
        for key in keys:
            a1 = mp.mpf(r["A1 direct"][key])
            pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * (mp.mpf(e["k"]) * mp.mpf(e[key]) - a1)) for e in r["rows"]
                   if mp.mpf(e["k"]) >= 50]
            fits = {}
            for lo, hi in pf.WINDOWS:
                sel = [(k, w) for k, w in pts if lo <= k <= hi]
                c1, res1 = pf.fit(sel, with_log)
                _, res0 = pf.fit(sel, pf.FORMS["D + a k + (E + F ln k)/sqrt k"])
                fits[(lo, hi)] = (c1[2], res1, res0)
            out[(name, key)] = dict(W={int(k): w for k, w in pts}, fits=fits)
    return out


def delta_sum(omega):
    """<delta3(r1) + delta3(r2)> on Phi(omega) and the slopes it predicts (see lnk_fits)."""
    side = Side(omega)
    d = (delta_entry(side.st.vec, side.ps, 1) + delta_entry(side.st.vec, side.ps, 2)) / side.N
    return d / (4 * mp.pi), Z ** 3 * mp.log(4) * d, Z ** 3 * d / 2


def product_beta(beta="1/2", kappas=("32", "512", "8192")):
    """X/dT2 by this file's code on the product state s(1) p_m(2) - p_m(1) s(2) with s = e^(-2r) and a screened
    p_m = x_m e^(-beta r), for eps_m = x_m h, h = e^(-kappa r) - c e^(-beta r), c = (2 beta/(kappa + beta))^5 (so that
    <e|p> = 0). A model of the 2p electron's screening in 2³P; as eps concentrates at the nucleus, the reduction of
    product_x with f = e^(-beta r) suggests X/dT2 -> 4 Z^3 J2 = 8 Z^4/(Z + beta)^4 (J2 = 2Z/(Z + beta)^4; 128/81 at
    beta = Z/2), checked here only numerically."""
    mp.mp.dps = ea.DPS
    one, two, be = Q(1), Q(2), Q(beta)
    phi = hv.Vec({(be, two): {(0, 0, 0): Q(-1)}}, {(two, be): {(0, 0, 0): one}})
    ps = t2.PhiSide(phi)
    N = hv.vec_dot((phi.V[1], phi.V[2]), (phi.V[1], phi.V[2]))
    out = []
    for ks in kappas:
        kap = Q(ks)
        c = (2 * be / (kap + be)) ** 5
        eps = hv.Vec({(kap, two): {(0, 0, 0): Q(-1)}, (be, two): {(0, 0, 0): c}},
                     {(two, kap): {(0, 0, 0): one}, (two, be): {(0, 0, 0): -c}})
        x = 2 * Z * (x_entry(eps, phi, 1) + x_entry(eps, phi, 2)) / N
        t = -2 * Z * (t2.k_entry(eps, ps, 1) + t2.k_entry(eps, ps, 2)) / N
        out.append((ks, x / t))
    return out, 8 * Q(Z) ** 4 / (Q(Z) + be) ** 4


def report(rec, res):
    om = rec["omega"]
    print(f"omega {om}: delta psi N {rec['N_dpsi']}, seconds {rec['seconds']}", flush=True)
    for k in ("B0", "Bp", "A0", "Ap"):
        r = res[k]
        print(f"   {k}: A1's delta psi part {mp.nstr(r['A1'], 16)}, T2 {mp.nstr(r['T2'], 16)}, X {mp.nstr(r['X'], 16)}, "
              f"Delta {mp.nstr(r['Delta'], 16)}, F_H {mp.nstr(r['F_H'], 16)}, D {mp.nstr(r['D'], 16)}; electron 2 - 1 "
              f"(over N): k {mp.nstr(r['sym']['k'], 2)}, x {mp.nstr(r['sym']['x'], 2)}, delta "
              f"{mp.nstr(r['sym']['delta'], 2)}", flush=True)
    for form in ("B", "A"):
        r = res["d" + form]
        p_, z_ = res[form + "p"], res[form + "0"]
        gap = max(abs(r[q] - (p_[q] - z_[q])) for q in ("T2", "X", "Delta", "F_H", "A1"))
        print(f"   change p - 0, form ({form}): dA1 {mp.nstr(r['A1'], 6)}, dT2 {mp.nstr(r['T2'], 6)}, dX "
              f"{mp.nstr(r['X'], 6)}, dDelta {mp.nstr(r['Delta'], 6)}, dF_H {mp.nstr(r['F_H'], 6)}; "
              f"dD = -dT2 + dX + dDelta + dF_H {mp.nstr(r['D'], 6)}, dD/dT2 {mp.nstr(r['D'] / r['T2'], 5)}; "
              f"dX/dT2 {mp.nstr(r['X'] / r['T2'], 5)}, dDelta/dT2 {mp.nstr(r['Delta'] / r['T2'], 5)}, "
              f"dF_H/dT2 {mp.nstr(r['F_H'] / r['T2'], 5)}; from the change's own Vec against the difference of the "
              f"two delta psi's parts: {mp.nstr(gap, 2)}", flush=True)
    if om in FIT_D:
        d = res["dB"]["D"]
        print(f"   section 93's fitted change of the rows' D (form (B), r2, window (100, 1e5)): {FIT_D[om]}; here "
              f"{mp.nstr(d, 5)}, ratio {mp.nstr(d / mp.mpf(FIT_D[om]), 4)}", flush=True)


def main(argv):
    if argv and argv[0] == "check":
        res = check(int(argv[1]) if len(argv) > 1 else 2)
        print(f"check omega {res['omega']}: <F|(r1/r1^3) . grad2 Phi>/pi^2 by the identity (x1), by the electron-2 form "
              "(x2) and by the direct finite-part quadrature (xd; singular coefficients c2, c1, over pi^2); the delta "
              "term at each nucleus (d1, d2)")
        for p in res["pairs"]:
            print(f"   {p['prim']}: x1 {mp.nstr(p['x1'], 18)}, x2 - x1 {mp.nstr(p['x2'] - p['x1'], 3)}, xd/x1 - 1 "
                  f"{float(p['xd'] / p['x1'] - 1):.2e}, c2 {p['c2']:.1e}, c1 {p['c1']:.1e}; d1 {mp.nstr(p['d1'], 12)}, "
                  f"d2 - d1 {mp.nstr(p['d2'] - p['d1'], 3)}")
        print("   <F|R>/(|F| |Phi|) on Phi's basis: " + ", ".join(mp.nstr(g, 2) for g in res["galerkin"]))
        print(f"   <Phi|R>/N {mp.nstr(res['phi_R'], 3)}; <Phi|(r1/r1^3) . grad2 Phi>/N {mp.nstr(res['phi_x'], 3)} "
              "(zero by parts)")
    elif argv and argv[0] == "rows":
        om = int(argv[1])
        workers = int(argv[2]) if len(argv) > 2 else 2
        print(f"W3c run 80: D = -T2 + X + Delta + F_H of P_pwf's delta psi part on Phi(omega {om}) for run 78's four delta "
              "psi, and the change from psteep_set(r4, 3) (NOTES.md section 96). Estimates on finite bases.", flush=True)
        rec, res = rows(om, workers)
        report(rec, res)
    elif argv and argv[0] == "product":
        print("W3c run 80: X, dT2 and Delta by he_2p_xd's code on the non-interacting 1s2p 3P state against run 79's "
              "closed forms (NOTES.md section 96). Exact on the right.", flush=True)
        for r in product_check():
            x79, t79 = hp._mpf(r["X79"]), hp._mpf(r["T79"])
            print(f"   kappa {r['kappa']}: X {mp.nstr(r['X'], 20)} (run 79: {mp.nstr(x79, 20)}, gap "
                  f"{mp.nstr(r['X'] - x79, 3)}); dT2 {mp.nstr(r['T2'], 20)} (run 79's dT1: {mp.nstr(t79, 20)}, gap "
                  f"{mp.nstr(r['T2'] - t79, 3)}); X/dT2 {mp.nstr(r['X'] / r['T2'], 10)}; Delta {mp.nstr(r['Delta'], 3)}",
                  flush=True)
    elif argv and argv[0] == "lnk":
        print("W3c run 80: a ln k / k^2 term in run 78's stored delta psi rows (he_2p_pwf_ps_rows; NOTES.md section 96). "
              "Fits of estimates on finite bases.", flush=True)
        for om in (4, 5, 6):
            dsum, per_rung, c_pred = delta_sum(om)
            print(f"   omega {om}: <delta3(r1) + delta3(r2)> {mp.nstr(dsum, 12)}; predicted rise of Delta per ratio-4 rung "
                  f"Z^3 ln 4 4pi<...> {mp.nstr(per_rung, 8)}; predicted c = (Z^3/2) 4pi<...> {mp.nstr(c_pred, 8)}",
                  flush=True)
        for (name, key), v in lnk_fits().items():
            W = v["W"]
            print(f"   {name} {key}: W(100) {mp.nstr(W[100], 7)}, W(1e4) {mp.nstr(W[10000], 7)}, W(1e5) {mp.nstr(W[100000], 7)}; "
                  "c by window (max residual with c; without): " + "; ".join(
                      f"({lo}, {hi}) {mp.nstr(c, 5)} ({mp.nstr(r1, 2)}; {mp.nstr(r0, 2)})"
                      for (lo, hi), (c, r1, r0) in v["fits"].items()), flush=True)
    elif argv and argv[0] == "beta":
        for be in argv[1:] or ["1", "1/2", "3/5"]:
            res, lim = product_beta(be)
            print(f"   product state, 2p exponent beta {be}: X/dT2 " + ", ".join(f"kappa {k}: {mp.nstr(v, 10)}" for k, v in res)
                  + f"; 8 Z^4/(Z + beta)^4 = {mp.nstr(hp._mpf(lim), 10)}", flush=True)
    elif argv and argv[0] == "qrows":           # qrows OMEGA LADDER WORKERS: P_pwf's Q part on the dense k grid
        om, lad, wk = int(argv[1]), argv[2], int(argv[3])
        print(f"W3c run 80: P_pwf's Q part (and delta psi part) on he_2p_pwf_ps.KS_DENSE, Phi(omega {om}), channel ladder "
              f"{lad} (he_2p_pwf.rows); its W(k) fitted with and without c ln k; prediction (one electron: "
              "hyd_pl1_lnk.py) c_Q = -C1 = -Z^3 pi <delta3(r1) + delta3(r2)> (NOTES.md section 96). Estimates.", flush=True)
        r = pw.rows(om, lad, wk, ks=pps.KS_DENSE)
        stored = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
        stored[f"Q rows {om} {lad}"] = r
        with open(ROWS, "w") as fh:
            json.dump(stored, fh, indent=1)
        import he_2p_pwf_ps_fit as pf
        mp.mp.dps = 30
        dsum, _, _ = delta_sum(om)
        c1 = Z ** 3 * mp.pi * dsum
        with_log = [lambda k: 1, lambda k: k, lambda k: mp.log(k), lambda k: 1 / mp.sqrt(k),
                    lambda k: mp.log(k) / mp.sqrt(k)]
        for key in ("Q", "B", "A"):
            a1 = mp.mpf(r["A1 direct"][key])
            pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * (mp.mpf(e["k"]) * mp.mpf(e[key]) - a1)) for e in r["rows"]
                   if mp.mpf(e["k"]) >= 50]
            fits = []
            for lo, hi in pf.WINDOWS:
                sel = [(kv, w) for kv, w in pts if lo <= kv <= hi]
                cc, r1 = pf.fit(sel, with_log)
                _, r0 = pf.fit(sel, pf.FORMS["D + a k + (E + F ln k)/sqrt k"])
                fits.append(f"({lo}, {hi}) c {mp.nstr(cc[2], 6)} = {mp.nstr(cc[2] / c1, 5)} C1 (residual "
                            f"{mp.nstr(r1, 2)}; without c {mp.nstr(r0, 2)})")
            print(f"   {key}: C1 = {mp.nstr(c1, 8)}; " + "; ".join(fits), flush=True)
    elif argv and argv[0] == "qfit":            # qfit OMEGA LADDER: the stored Q rows with a sqrt k (B1-type) term too
        om, lad = int(argv[1]), argv[2]
        import he_2p_pwf_ps_fit as pf
        r = json.load(open(ROWS))[f"Q rows {om} {lad}"]
        mp.mp.dps = 30
        dsum, _, _ = delta_sum(om)
        c1 = Z ** 3 * mp.pi * dsum
        b1 = mp.sqrt(2) * Z ** 2 * mp.pi * dsum
        form = [lambda k: k, lambda k: mp.sqrt(k), lambda k: mp.log(k), lambda k: 1, lambda k: 1 / mp.sqrt(k),
                lambda k: mp.log(k) / mp.sqrt(k)]
        print(f"W3c run 80: the stored Q rows (omega {om}, {lad}) and their sum with the delta psi part (B), W(k) = "
              "k [k T - A1] fitted by a k + b sqrt k + c ln k + d + (e + f ln k)/sqrt k, as for one electron "
              f"(hyd_pl1_lnk.py); appendix A's C1 = {mp.nstr(c1, 8)}, B1 = {mp.nstr(b1, 8)} (NOTES.md section 96). "
              "Estimates.", flush=True)
        for key in ("Q", "B", "Q+B"):
            if key == "Q+B":
                a1 = mp.mpf(r["A1 direct"]["Q"]) + mp.mpf(r["A1 direct"]["B"])
                val = lambda e: mp.mpf(e["Q"]) + mp.mpf(e["B"])  # noqa: E731
            else:
                a1 = mp.mpf(r["A1 direct"][key])
                val = lambda e, key=key: mp.mpf(e[key])  # noqa: E731
            pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * (mp.mpf(e["k"]) * val(e) - a1)) for e in r["rows"]
                   if mp.mpf(e["k"]) >= 50]
            out = []
            for lo, hi in ((100, 10000), (200, 30000), (100, 100000), (300, 100000)):
                sel = [(kv, w) for kv, w in pts if lo <= kv <= hi]
                cc, res = pf.fit(sel, form)
                out.append(f"({lo}, {hi}) c {mp.nstr(cc[2], 6)} = {mp.nstr(cc[2] / c1, 4)} C1, b {mp.nstr(cc[1], 6)} = "
                           f"{mp.nstr(cc[1] / b1, 4)} B1 (residual {mp.nstr(res, 2)})")
            print(f"   {key}: " + "; ".join(out), flush=True)
    elif argv and argv[0] == "rungs":
        om = int(argv[1])
        print(f"W3c run 80: the parts of D for delta psi (B) by rungs of the s-steep ladder, then of the p-steep set, on "
              f"Phi(omega {om}) (NOTES.md section 96). Estimates on finite bases.", flush=True)
        out = rung_study(om, int(argv[2]) if len(argv) > 2 else 2)
        stored = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
        stored[f"rungs {om}"] = [{q: (mp.nstr(v, 20) if isinstance(v, mp.mpf) else v) for q, v in r.items()} for r in out]
        with open(ROWS, "w") as fh:
            json.dump(stored, fh, indent=1)
    elif argv and argv[0] == "single":
        om = int(argv[1])
        ladder = argv[2] if len(argv) > 2 else "r2"
        fb0, extra = pps.response_sets(om)
        want = [(1, 0, 1, "3/5", "2"), (1, 0, 0, "5/2", "5/2"), (0, 0, 0, "3/5", "8"), (0, 0, 0, "8", "2")]
        pool = {dp.key(f): f for f in fb0 + extra}
        prims = [pool[w] for w in want]
        print(f"W3c run 80: rows T_F(k) for single functions F against D = -T2 + X + Delta + F_H on Phi(omega {om}), "
              f"channel ladder {ladder} (NOTES.md section 96). Estimates on finite bases.", flush=True)
        out = single_rows(om, prims, ladder)
        stored = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
        stored[f"single {om} {ladder}"] = out
        with open(ROWS, "w") as fh:
            json.dump(stored, fh, indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
