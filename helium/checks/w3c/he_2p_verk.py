"""W3c (blind checker), run 73: P_ver(k) of helium 2³P at k >= 0 in the three even channels, with the 2³S double pole
of the ³S channel deflated and its Laurent coefficients taken from the same matrices (NOTES.md section 87; section 86's
item 2). Blind to the lead (section 0). Every value on a finite basis is an estimate; the checks compare two routes to
the same exact quantity. No integral over k, no value of E_L1, no QED number.

Per even channel L (run 36's weights W_L, he_2p_channels), with M_L(k) = H_L - (E - k) S_L and x_L = M_L(k)^-1 b_L
(b_L run 36's velocity sources), section 85's matrix route is

    P_ver,N(k) = sum_L W_L F_L(k)/N - <P^2>/2,      F_L(k) = x^T G_L(k) x + 2 q_L^T x + k b_L^T x,
    G_L(k) = HB_L(E) - 2 k QB_L(E) - (k^2/2 + <H_B>) S_L,   HB(E) = HB0 - (E^2/2) S + 2 E Qm,   QB(E) = Qm - (E/2) S,

with q_L = <chi|Q|v_L> - (E/2) b_L: he_2p_verd.pver_n0's matrices and sources, at every k. In ³S the lowest state s
(s^T S s = 1, energy E_s; he_2p_pk.Channels' refinement) is 2³S, below 2³P: k0 = E - E_s > 0. With c = s^T b,
b_perp = b - S s c and y(k) = (M(k) + S s s^T S)^-1 b_perp (no pole; s^T S y = 0), x = c s/(k - k0) + y, so

    F_S(k) = beta/(k - k0)^2 + alpha/(k - k0) + R_S(k),
    beta   = c^2 g(k0),     g(k) = s^T G(k) s = g0 + g1 (k - k0) + g2 (k - k0)^2   (exactly quadratic in k),
    alpha  = c^2 g1 + 2 c h(k0) + 2 c q^T s + k0 c^2,     h(k) = s^T G(k) y(k),
    R_S(k) = c^2 (g2 + 1) + 2 c [h(k) - h(k0)]/(k - k0) + y^T G y + 2 q^T y + k b^T y,

(the c^2 from k c^2/(k - k0) = c^2 + k0 c^2/(k - k0)); R_S is smooth at k0, where the difference quotient is
h'(k0) = s^T G'(k0) y(k0) - s^T G(k0) M_s(k0)^-1 S y(k0). Since HB(E) - 2 k0 QB(E) - k0^2/2 = HB(E - k0) and
E - k0 = E_s, g0 = <s|H_B(E_s)|s> - <H_B>: beta W_S/N = A [<s|H_B(E_s)|s> - <H_B>], A = W_S c^2/N the 2³S residue of
P(k) (section 49) and the bracket section 85's double-pole factor (he_2p_ver.s_state). In section 48's convention,
P1 = alpha'/(k0 - k) + beta'/(k0 - k)^2 + R, the coefficients are alpha' = -alpha W_S/N and beta' = beta W_S/N.

Checks (`rows`):
  (a) at k = 0 and 1 the deflated ³S form equals the plain ball solve of the ³S channel;
  (b) alpha and beta read off plain solves at k0 -+ delta (the full row's Laurent expansion:
      beta = delta^2 (F+ + F-)/2 + O(delta^2), alpha = delta (F+ - F-)/2 + O(delta^2)) equal the deflated values
      (section 48's guard);
  (c) at k = 0 the rows equal he_2p_verd.pver_n0's solve on the same bases (section 86's column);
  (d) at large k, P_ver,N(k) = c_N + a_N/k + O(k^-2) on a finite basis (x = S^-1 b/k - S^-1 (H - E S) S^-1 b/k^2 + ...):
      c_N = (1/2) sum_L W_L b^T S^-1 b/N - <P^2>/2, minus half section 49's source gap, and
      a_N = 2 sum_L W_L (q^T S^-1 b - b^T S^-1 QB S^-1 b)/N, which vanishes on a complete basis (the exact P_ver has no
      1/k term, section 39). So k (P_ver,N - c_N) must tend to a_N; P_ver,N - c_N is P_ver,N with the basis's own
      <P^2>_N = sum_L W_L b^T S^-1 b/N in place of <P^2>, section 39's choice for 2³S.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verk.py rows OMEGA [LADDER [WORKERS]]   (LADDER: a name in
      he_2p_pwf.LADDERS or "none"; rows saved in he_2p_verk_rows/)
"""
import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_verd as vd  # noqa: E402  (registers the ³Dᵉ channel in he_2p_ver.build)

ver, C, dp, hv, hp, ea = vd.ver, vd.C, vd.dp, vd.hv, vd.hp, vd.ea
KS = ("0", "0.01", "k0", "0.1", "1", "10", "100", "1000", "10000", "100000")
PREC = 400


def _a(v):
    return flint.arb(mp.nstr(v, ea.DPS + 5))


def _m(v, d=45):
    return mp.mpf(v.mid().str(d, radius=False))


def channel_data(omega, ladder=None, workers=3, hb_av=None, prec=PREC, channels=("S", "Pe", "De"), others=None,
                 approx_s=False, extra=0):
    """The three even channels' matrices and sources for P_ver on chan_for(omega) (steep pairs of he_2p_pwf.LADDERS[ladder]
    if given), as in he_2p_verd.pver_n0, in arb at prec bits; and the ³S state s (two inverse-iteration steps after
    solver.lowest_eigenvalue, as he_2p_pk.Channels), k0, c and b_perp. `channels` (run 81) builds only some of them, and
    rows() needs all three; without "S" (run 82) there is no pole, s or k0. `others` (run 82) replaces chan_for's partner
    exponents of the steep pairs (default ("3/5", "2")). approx_s (run 85, NOTES.md section 101): refine s by
    he_2p_pk_approx.refine (approximate solves) instead of ball solves, for ladders on which those fail (r2xq).
    extra (run 88, NOTES.md section 104): chan_for's `extra`, that many more powers on Phi's own exponent sets in every
    channel, at the same Phi (he_2p_pwf.rows' extra, run 87); 0 builds exactly as before."""
    import he_2p_pwf as pw
    from solver import lowest_eigenvalue
    mp.mp.dps = ea.DPS
    t0 = time.time()
    if hb_av is None:
        hb_av = mp.mpf(dp.fmt(dp.first(omega)["HB"], 45))
    dp.hb.install()
    vd.all_terms((1, 2, 3))
    st = dp.State(omega)
    vec = st.vec
    E = mp.mpf(dp.fmt(st.E, 45))
    X = (vec.V[1], vec.V[2])
    N = hv.vec_dot(X, X)
    p2 = pw.a1_direct(st)["P2"]
    steep = pw.LADDERS[ladder] if ladder and ladder != "none" else ()
    chan = C.chan_for(omega, ver.SETS, extra, steep=steep) if others is None else \
        C.chan_for(omega, ver.SETS, extra, steep=steep, others=tuple(others))
    xq = flint.fmpq_mat([[x] for x in st.xq])
    data = {"omega": omega, "ladder": ladder or "none", "E": E, "N": N, "<P^2>": p2, "<H_B>": hb_av, "prec": prec,
            "ch": {}, "seconds": {}}
    if extra:
        data["extra"] = extra
    old = flint.ctx.prec
    for L in channels:
        t1 = time.time()
        basis = chan[L]
        n = len(basis)
        mats = ver.build(basis, workers, L=L)
        H, S = C.channel_matrices(L, basis)
        b = C.source_matrix(L, basis, st.basis, "vel") * xq
        if L == "S":
            _, qr = ver.sources(basis, ver.div_phi(vec), workers)
        elif L == "Pe":
            D = ver.curl_phi(vec)
            qr = [2 * vd.integ(hp.prim_fn(p), D, vd.mul(ver.QMON, ver.C2)) for p in basis]
        else:
            _, qr = vd.de_sources(basis, vd.de_source_fns(vec, "vel"))
        flint.ctx.prec = prec
        try:
            Ea = _a(E)
            HB0 = ver._arbm({i: {j: mp.fsum(ver.hb_parts({k: mats[k][i][j] for k in ver.NAMES}).values())
                                 for j in range(n)} for i in range(n)}, n)
            Qm, Sm = ver._arbm(mats["Qm"], n), ver._arbm(mats["S"], n)
            ba = flint.arb_mat(b)
            d = {"n": n, "H": flint.arb_mat(H), "S": flint.arb_mat(S), "b": ba, "Sm": Sm, "Qm": Qm,
                 "HBE": HB0 - (Ea * Ea / 2) * Sm + 2 * Ea * Qm, "QBE": Qm - (Ea / 2) * Sm,
                 "q": flint.arb_mat([[_a(qr[i]) - Ea / 2 * ba[i, 0]] for i in range(n)])}
            if L == "S":
                d["exact"] = (H, S)
        finally:
            flint.ctx.prec = old
        data["ch"][L] = d
        data["seconds"][L] = round(time.time() - t1)
    if "S" not in data["ch"]:
        data["seconds"]["all"] = round(time.time() - t0)
        return data
    flint.ctx.prec = prec
    try:
        d = data["ch"]["S"]
        _, u = lowest_eigenvalue(d["exact"][0], d["exact"][1], Fraction(-2176, 1000), prec=prec)
        s = u * (1 / (u.transpose() * d["S"] * u)[0, 0].sqrt())
        if approx_s:
            import he_2p_pk_approx as pka
            s = pka.refine(d["H"], d["S"], s)
        steps = 0 if approx_s else 2
        for _ in range(steps):      # as he_2p_pk.Channels: the vector to about 1e-50 (c is first order in its error)
            rho = (s.transpose() * d["H"] * s)[0, 0] - flint.arb("1e-35")
            z = (d["H"] - rho * d["S"]).solve(d["S"] * s)
            s = z * (1 / (z.transpose() * d["S"] * z)[0, 0].sqrt())
            s = flint.arb_mat([[s[i, 0].mid()] for i in range(s.nrows())])
            s = s * (1 / (s.transpose() * d["S"] * s)[0, 0].sqrt())
        d["s"] = s
        d["Es"] = (s.transpose() * d["H"] * s)[0, 0]
        data["k0"] = _a(E) - d["Es"]
        d["c"] = (s.transpose() * d["b"])[0, 0]
        d["Ss"] = d["S"] * s
        d["bperp"] = d["b"] - d["Ss"] * d["c"]
    finally:
        flint.ctx.prec = old
    data["seconds"]["all"] = round(time.time() - t0)
    return data


def _G(d, k, hb):
    return d["HBE"] - (2 * k) * d["QBE"] - (k * k / 2 + hb) * d["Sm"]


def plain_F(d, E, k, hb, ball=False):
    """F_L(k) by a plain solve of M_L(k) x = b_L (ball solve if ball, else approximate)."""
    M = d["H"] - (E - k) * d["S"]
    x = M.solve(d["b"]) if ball else M.solve(d["b"], algorithm="approx")
    return (x.transpose() * _G(d, k, hb) * x)[0, 0] + 2 * (d["q"].transpose() * x)[0, 0] + k * (d["b"].transpose() * x)[0, 0]


class SPole:
    """The ³S channel's Laurent split F_S = beta/(k - k0)^2 + alpha/(k - k0) + R_S(k) (module docstring)."""

    def __init__(self, d, E, k0, hb):
        self.d, self.E, self.k0, self.hb = d, E, k0, hb
        s, c = d["s"], d["c"]
        sT = s.transpose()
        self.a = (sT * d["HBE"] * s)[0, 0]
        self.bq = (sT * d["QBE"] * s)[0, 0]
        self.sig = (sT * d["Sm"] * s)[0, 0]
        self.g0 = self.a - 2 * k0 * self.bq - (k0 * k0 / 2 + hb) * self.sig
        self.g1 = -2 * self.bq - k0 * self.sig
        self.g2 = -self.sig / 2
        self.qs = (d["q"].transpose() * s)[0, 0]
        Ms0, y0, G0 = self._y(k0)
        self.y0 = y0
        self.h0 = (sT * G0 * y0)[0, 0]
        yp = -Ms0.solve(d["S"] * y0, algorithm="approx")
        Gp = -2 * d["QBE"] - k0 * d["Sm"]
        self.hp0 = (sT * Gp * y0)[0, 0] + (sT * G0 * yp)[0, 0]
        self.beta = c * c * self.g0
        self.alpha = c * c * self.g1 + 2 * c * self.h0 + 2 * c * self.qs + k0 * c * c

    def _y(self, k):
        d = self.d
        Ms = d["H"] - (self.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
        return Ms, Ms.solve(d["bperp"], algorithm="approx"), _G(d, k, self.hb)

    def smooth(self, k, at_pole=False):
        d, c = self.d, self.d["c"]
        if at_pole:
            y, G, dq = self.y0, _G(d, self.k0, self.hb), self.hp0
            k = self.k0
        else:
            _, y, G = self._y(k)
            dq = ((d["s"].transpose() * G * y)[0, 0] - self.h0) / (k - self.k0)
        return (c * c * (self.g2 + 1) + 2 * c * dq + (y.transpose() * G * y)[0, 0] + 2 * (d["q"].transpose() * y)[0, 0]
                + k * (d["b"].transpose() * y)[0, 0])

    def full(self, k):
        t = k - self.k0
        return self.beta / (t * t) + self.alpha / t + self.smooth(k)

    def hb_s(self):
        """<s|H_B(E_s)|s> from these matrices: HB(E_s) = HB(E) + ((E^2 - E_s^2)/2) S + 2 (E_s - E) Qm."""
        d, s = self.d, self.d["s"]
        E, Es = self.E, d["Es"]
        M = d["HBE"] + ((E * E - Es * Es) / 2) * d["Sm"] + 2 * (Es - E) * d["Qm"]
        return (s.transpose() * M * s)[0, 0]


def rows(omega, ladder=None, workers=3, ks=KS, hb_av=None, delta="1e-30", prec=PREC, data=None):
    """P_ver,N(k) at the nodes ks with the ³S double pole split off, and the checks (a) to (d) of the module docstring."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    if data is None:
        data = channel_data(omega, ladder, workers, hb_av, prec)
    E, N, p2, hb_av, k0 = data["E"], data["N"], data["<P^2>"], data["<H_B>"], data["k0"]
    out = {"omega": omega, "ladder": data["ladder"], "sizes": {L: d["n"] for L, d in data["ch"].items()},
           "E": mp.nstr(E, 20), "<H_B>": mp.nstr(hb_av, 16), "<P^2>": mp.nstr(p2, 16),
           "seconds build": data["seconds"]}
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ea, hb, Na = _a(E), _a(hb_av), _a(N)
        W = {L: flint.arb(C.WEIGHTS[L]) for L in data["ch"]}
        dS = data["ch"]["S"]
        sp = SPole(dS, Ea, k0, hb)
        A = W["S"] * dS["c"] ** 2 / Na
        out["k0"] = k0.mid().str(20, radius=False)
        out["E_s"] = dS["Es"].mid().str(20, radius=False)
        out["A = W_S c^2/N"] = (A).mid().str(16, radius=False)
        out["beta W_S/N"] = (W["S"] * sp.beta / Na).mid().str(16, radius=False)
        out["alpha W_S/N"] = (W["S"] * sp.alpha / Na).mid().str(16, radius=False)
        hbs = sp.hb_s()
        out["<s|H_B(E_s)|s>"] = hbs.mid().str(16, radius=False)
        out["g0 = s^T G(k0) s"] = sp.g0.mid().str(16, radius=False)
        out["g0 - (<s|H_B(E_s)|s> - <H_B> s^T S s)"] = (sp.g0 - (hbs - hb * sp.sig)).mid().str(3, radius=False)
        # (a) the deflated form against plain ball solves, away from k0
        chk = {}
        for kstr in ("0", "1"):
            k = flint.arb(kstr)
            pl = plain_F(dS, Ea, k, hb, ball=True)
            chk[kstr] = mp.nstr(abs(_m(sp.full(k) - pl)) / abs(_m(pl)), 3)
        out["(a) |deflated - plain| / |plain|, ³S"] = chk
        # (b) the Laurent coefficients off plain solves at k0 -+ delta
        dl = flint.arb(delta)
        Fp, Fm = plain_F(dS, Ea, k0 + dl, hb), plain_F(dS, Ea, k0 - dl, hb)
        be, al = dl * dl * (Fp + Fm) / 2, dl * (Fp - Fm) / 2
        out["(b) delta"] = delta
        out["(b) beta: plain - deflated, over beta"] = mp.nstr(_m(be - sp.beta) / _m(sp.beta), 3)
        out["(b) alpha: plain - deflated, over alpha"] = mp.nstr(_m(al - sp.alpha) / _m(sp.alpha), 3)
        # (d) the basis's large-k limit
        lim, aN = flint.arb(0), flint.arb(0)
        for L, d in data["ch"].items():
            z = d["S"].solve(d["b"], algorithm="approx")
            lim += W[L] * (d["b"].transpose() * z)[0, 0] / Na
            aN += 2 * W[L] * ((d["q"].transpose() * z)[0, 0] - (z.transpose() * d["QBE"] * z)[0, 0]) / Na
        p2a = _a(p2)
        cN = lim / 2 - p2a / 2
        out["(d) limit c_N = (1/2) sum W b^T S^-1 b/N - <P^2>/2"] = mp.nstr(_m(cN), 12)
        out["(d) the basis's 1/k constant a_N = 2 sum W (q^T S^-1 b - b^T S^-1 QB S^-1 b)/N"] = mp.nstr(_m(aN), 12)
        table = []
        for kstr in ks:
            at = kstr == "k0"
            k = k0 if at else flint.arb(kstr)
            parts = {"S smooth": W["S"] * sp.smooth(k, at_pole=at) / Na}
            for L in ("Pe", "De"):
                parts[L] = W[L] * plain_F(data["ch"][L], Ea, k, hb) / Na
            smooth = parts["S smooth"] + parts["Pe"] + parts["De"] - p2a / 2
            entry = {"k": kstr, "smooth": smooth.mid().str(25, radius=False),
                     **{L: v.mid().str(20, radius=False) for L, v in parts.items()}}
            if not at:
                t = k - k0
                pole = W["S"] * (sp.beta / (t * t) + sp.alpha / t) / Na
                entry["P_ver,N"] = (smooth + pole).mid().str(25, radius=False)
                entry["k P_ver,N"] = (k * (smooth + pole)).mid().str(20, radius=False)
                entry["k (P_ver,N - c_N)"] = (k * (smooth + pole - cN)).mid().str(20, radius=False)
            table.append(entry)
            print(f"  k {kstr:>7}: smooth {mp.nstr(mp.mpf(entry['smooth']), 15):>20}"
                  + (f"   P_ver,N {mp.nstr(mp.mpf(entry['P_ver,N']), 15):>20}   k P_ver,N "
                     f"{mp.nstr(mp.mpf(entry['k P_ver,N']), 12)}   k (P_ver,N - c_N) "
                     f"{mp.nstr(mp.mpf(entry['k (P_ver,N - c_N)']), 12)}" if not at else ""), flush=True)
        out["rows"] = table
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    print({k: v for k, v in out.items() if k != "rows"}, flush=True)
    return out


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0] == "rows":
        om = int(args[1]) if len(args) > 1 else 2
        lad = args[2] if len(args) > 2 else "none"
        w = int(args[3]) if len(args) > 3 else 3
        r = rows(om, lad, w)
        path = os.path.join(HERE, "he_2p_verk_rows", f"{r['ladder']}_w{om}.json")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            json.dump(r, fh, indent=1)
    else:
        raise SystemExit(__doc__)
