"""W3c (blind checker), run 60: the subtracted form's rows of P_L3 for 2³P at k >= 0, the T and W parts of all six
channels together, with the ³Pᵒ channel's own level and the ³S channel's 2³S pole deflated (NOTES.md section 73).
Pointwise rows on trial bases only: no integral over k, no QED number, no rule.

The split (YPP18 v3 appendix C; section 27 for 2³S, sections 67 and 70 for 2³P): P_L3(k) = G3 k + F3 + R(k)/10, and on
the bases

    Q_N(k) = -R_N(k)/10 = sum_L Q_L(k),   Q_L(k) = c_L u_L^T (H_L - (E - k) S_L)^-1 v_L / N,
    odd channels ³Fᵒ, ³Dᵒ, ³Pᵒ:  c_L = (3/10) w_L (w = 1, 2/3, 3/5; he_2p_t0.TWEIGHTS),   u = v = sigma x,
    even channels ³S, ³Pᵉ, ³Dᵉ:  c_L = -(1/5) w_L (he_2p_channels.WEIGHTS),            u = eta x, v = zeta x,

sigma, eta, zeta, H and S by he_2p_sub_fast on the bases of he_2p_t0.t_chan and he_2p_channels.chan_for: the same
bases, sources and formulas as he_2p_sub_fast.readings and even_readings, so Q_L(0) is their reading "sub" and
-c_L u^T S^-1 v / N their A3_N part. E_L3 needs k R_N(k)/10 = -k Q_N(k) and its large-k constants. On a basis

    k R_N(k)/10 = A3_N + C_N/k + O(1/k^2),   A3_N = -sum_L c_L u^T S^-1 v / N,   C_N = sum_L c_L u^T S^-1 (H - E S) S^-1 v / N,

since k (H - (E - k) S)^-1 = S^-1 - S^-1 (H - E S) S^-1 / k + O(1/k^2).

Two levels of the bases lie at or below E, so Q_N has two poles at k > 0:
  ³Pᵒ: the basis's own 2³P level z (S-normalized; he_2p_sub.po_own_level's inverse iteration, shift -2.134):
       k_p = E - E_z, tiny;
  ³S:  the 2³S level z (he_2p_pk.Channels' shift -2.176 and the same inverse iteration): k_s = E - E_z, about 0.042.
Each is deflated as he_2p_pl3.TChannels and he_2p_w.WChannels deflate them for the direct form:

    Q_L(k) = A_L/(k_L - k) + Q_L,smooth(k),   A_L = -c_L (z^T u)(z^T v) / N,
    Q_L,smooth(k) = c_L u_perp^T (M(k) + mu S z z^T S)^-1 v_perp / N,   u_perp = u - S z (z^T u), the same for v,

M(k) = H - (E - k) S, mu = 1. For an exact z, z^T sigma = <z|(E - H)|X> = k_p z^T b (b the plain velocity source), so
the subtracted residue in ³Pᵒ is k_p^2 times the direct form's (he_2p_pl3's A_p); in ³S, z^T eta = k_s z^T b_w and
z^T zeta = k_s z^T b_vel. On a basis z is not exact, so these ratios measure z.

Checks printed (`case`; tests/test_w3c_2p_sub_rows.py):
  (R1) Q_L(0) and the A3_N parts against the stored readings of the same bases (he_2p_sub_readings2_output.txt,
       he_2p_sub_even_readings_output.txt; he_2p_sub_fast.agree's rule: within the printed radii + 2e-12 relative);
  (R2) deflated (pole + smooth) against the plain solve, at every k of the grid (no k of the grid is a pole);
  (R3) A_L against (k_L - k) Q_L(k) by plain solves at k = k_L -+ delta, averaged (delta = 1e-8 k_L);
  (R4) k (k R_N/10 - A3_N) against C_N at k = 1e12, 1e14 and 1e16 (the gap falls like 1/k; the cancellation needs every
       input at prec bits);
  (R5) the residue ratios z^T sigma / (k_p z^T b) in ³Pᵒ, z^T eta / (k_s z^T b_w) and z^T zeta / (k_s z^T b_vel) in ³S.
And (`plateau`): (R6) P_N^dir(k) + Q_N(k) - G3 k on the same bases, which should stay near F3 at small k.

Run:  python helium/checks/w3c/he_2p_sub_rows.py OMEGA [KAPPA ...]   (the checks and rows on the shared 2³P state at
      OMEGA, both parities' bases with these steep rungs, e.g. 5 10 40 160 640 2560 for std5)
      python helium/checks/w3c/he_2p_sub_rows.py plateau OMEGA [KAPPA ...]   ((R6) on the same bases)
      python helium/checks/w3c/he_2p_sub_rows.py eigtrial OMEGA CHANNEL[,CHANNEL] [KAPPA ...]   (the pseudostate route,
          timed, against the plain solves)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_odd as odd  # noqa: E402
import he_2p_sub_fast as fast  # noqa: E402

ODD, EVEN = ("Fo", "Do", "Po"), ("S", "Pe", "De")
POLE_SHIFT = {"Po": Fraction(-2134, 1000), "S": Fraction(-2176, 1000)}
KS = ("0", "1/1000", "1/100", "1/10", "1", "10", "100", "1000", "10000", "100000", "1000000")
BIG_KS = ("1000000000000", "100000000000000", "10000000000000000")


def kval(name):
    p = (name.split("/") + ["1"])[:2]
    return flint.arb(flint.fmpq(int(p[0]), int(p[1])))


def level(H, S, Ha, Sa, shift, prec):
    """The lowest level z of (H, S) near shift (solver.lowest_eigenvalue), S-normalized and refined by two inverse-iteration
    steps at the Rayleigh quotient minus 1e-35, midpoints kept (he_2p_sub.po_own_level, he_2p_pk.Channels): (E_z, z)."""
    from solver import lowest_eigenvalue
    _, z = lowest_eigenvalue(H, S, shift, prec=prec)
    z = z * (1 / (z.transpose() * Sa * z)[0, 0].sqrt())
    for _ in range(2):
        rho = (z.transpose() * Ha * z)[0, 0] - flint.arb("1e-35")
        y = (Ha - rho * Sa).solve(Sa * z)
        z = y * (1 / (y.transpose() * Sa * y)[0, 0].sqrt())
        z = flint.arb_mat([[z[i, 0].mid()] for i in range(z.nrows())])
        z = z * (1 / (z.transpose() * Sa * z)[0, 0].sqrt())
    return (z.transpose() * Ha * z)[0, 0], z


class SubRows:
    """The six channels' parts of Q_N(k) = -R_N(k)/10 on the shared 2³P state at omega (arb, prec bits)."""

    def __init__(self, omega, steep=(), prec=384, channels=ODD + EVEN, show=None):
        import he_2p_channels as hc
        import he_2p_t0 as t0
        from states import STATE_SETUPS, solve_state
        self.omega, self.steep, self.prec = omega, tuple(steep), prec
        self.st = st = solve_state("2^3P", omega, prec=prec)
        sets = STATE_SETUPS["2^3P"]["sets"]
        chan_o = t0.t_chan(omega, sets, steep=steep) if any(L in ODD for L in channels) else {}
        chan_e = hc.chan_for(omega, sets, 0, steep=steep) if any(L in EVEN for L in channels) else {}
        with self._ctx():
            # N inside the prec-bit context: formed outside it (FLINT's default 53 bits, as a first version of this
            # module did) it carries a radius of about 1e-16 relative, which swamps (R4)
            xa = flint.arb_mat([[v] for v in st.x])
            self.E, self.N, self.data = st.energy, 6 * st.s, {}
            for L in channels:
                t = time.time()
                integ = fast.FastIntegrator()
                if L in ODD:
                    basis = chan_o[L]
                    if L == "Po":
                        H, S = fast.matrices("Po", basis, 2, 1, integ)
                    else:
                        H, S = odd.fast_matrices(L, basis, 2)
                    Bv = fast.source_b(L, basis, st.basis, "vel", integ)
                    sig, _ = fast.sigma_fast(L, basis, st.basis, self.E, 2, 1, integ, prec, Bv, {})
                    flint.ctx.prec = prec
                    u = sig * xa
                    d = dict(c=3 * flint.arb(t0.TWEIGHTS[L]) / 10, u=u, v=u, b=flint.arb_mat(Bv) * xa)
                else:
                    basis = chan_e[L]
                    H, S = hc.channel_matrices(L, basis)
                    eta, zeta, Bw, Bvel, _ = fast.even_sources(L, basis, st.basis, self.E, 2, 1, integ, prec)
                    flint.ctx.prec = prec
                    d = dict(c=-flint.arb(hc.WEIGHTS[L]) / 5, u=eta * xa, v=zeta * xa, bw=flint.arb_mat(Bw) * xa,
                             bvel=flint.arb_mat(Bvel) * xa)
                d.update(n=len(basis), H=flint.arb_mat(H), S=flint.arb_mat(S))
                if L in POLE_SHIFT:
                    Ez, z = level(H, S, d["H"], d["S"], POLE_SHIFT[L], prec)
                    Sz = d["S"] * z
                    cu, cv = (z.transpose() * d["u"])[0, 0], (z.transpose() * d["v"])[0, 0]
                    d.update(z=z, Ez=Ez, kpole=self.E - Ez, Sz=Sz, cu=cu, cv=cv, uperp=d["u"] - Sz * cu,
                             vperp=d["v"] - Sz * cv, A=-d["c"] * cu * cv / self.N)
                    if L == "Po":
                        d["ratio"] = (cu / (d["kpole"] * (z.transpose() * d["b"])[0, 0]),)
                    else:
                        d["ratio"] = (cu / (d["kpole"] * (z.transpose() * d["bw"])[0, 0]),
                                      cv / (d["kpole"] * (z.transpose() * d["bvel"])[0, 0]))
                y = d["S"].solve(d["v"])
                ys = d["S"].solve(d["u"])
                d["A3"] = -d["c"] * (d["u"].transpose() * y)[0, 0] / self.N
                d["C"] = d["c"] * (ys.transpose() * (d["H"] - self.E * d["S"]) * y)[0, 0] / self.N
                d["seconds"] = time.time() - t
                self.data[L] = d
                if show is not None:
                    show(L, d)

    def _ctx(self):
        prec = self.prec

        class _C:
            def __enter__(s2):
                s2.old = flint.ctx.prec
                flint.ctx.prec = prec

            def __exit__(s2, *a):
                flint.ctx.prec = s2.old
        return _C()

    def plain(self, L, k):
        """Q_L(k) = c_L u^T M(k)^-1 v / N by a plain solve."""
        with self._ctx():
            d = self.data[L]
            M = d["H"] - (self.E - k) * d["S"]
            return d["c"] * (d["u"].transpose() * M.solve(d["v"]))[0, 0] / self.N

    def smooth(self, L, k, mu=1):
        """Q_L,smooth(k) = c_L u_perp^T (M(k) + mu S z z^T S)^-1 v_perp / N (³Pᵒ and ³S only)."""
        with self._ctx():
            d = self.data[L]
            M = d["H"] - (self.E - k) * d["S"] + mu * d["Sz"] * d["Sz"].transpose()
            return d["c"] * (d["uperp"].transpose() * M.solve(d["vperp"]))[0, 0] / self.N

    def pole(self, L, k):
        d = self.data[L]
        with self._ctx():
            return d["A"] / (d["kpole"] - k)

    def residue_plain(self, L, rel="1e-8"):
        """(R3): (k_L - k) Q_L(k) by plain solves at k_L -+ delta, averaged; delta = rel k_L."""
        d = self.data[L]
        with self._ctx():
            dl = d["kpole"] * flint.arb(rel)
            side = [(d["kpole"] - k) * self.plain(L, k) for k in (d["kpole"] - dl, d["kpole"] + dl)]
            return (side[0] + side[1]) / 2

    def row(self, k):
        """{L: (plain, deflated or None)} at k (deflated = pole + smooth in ³Pᵒ and ³S)."""
        out = {}
        for L in self.data:
            p = self.plain(L, k)
            out[L] = (p, self.pole(L, k) + self.smooth(L, k) if L in POLE_SHIFT else None)
        return out


def stored_odd(omega, steep, path=None):
    """The stored odd-channel readings of these bases, parsed: every block of he_2p_sub_readings2_output.txt headed
    'python he_2p_sub.py read OMEGA KAPPA ...' or '... readch OMEGA CHANNEL[,CHANNEL] KAPPA ...' (he_2p_sub.py or
    he_2p_sub_fast.py) with exactly these rungs, the first block holding a channel winning ({} if none)."""
    import re
    lines = open(path or fast.READINGS2, encoding="utf-8").read().split("\n")
    pat = re.compile(r"^== python he_2p_sub(?:_fast)?\.py (?:read|readch) (\d+)(?: (?:[A-Z][a-z]+,?)+)?((?: [0-9]+)*)$")
    out = {}
    for i, line in enumerate(lines):
        m = pat.match(line)
        if not m or int(m.group(1)) != omega or tuple(m.group(2).split()) != tuple(steep):
            continue
        e = next((j for j in range(i + 1, len(lines)) if lines[j].startswith("== ") or lines[j].startswith("# ")),
                 len(lines))
        for L, d in fast.parse_channels(lines[i + 1:e]).items():
            out.setdefault(L, d)
    return out


def stored_even(omega, steep):
    lines = open(fast.EVEN_READINGS, encoding="utf-8").read().split("\n")
    allv = fast.parse_even(lines)
    return {L: allv[(omega, tuple(steep), 0, L)] for L in EVEN if (omega, tuple(steep), 0, L) in allv}


def _close(new, old, slack=mp.mpf("2e-12")):
    """|new - old| and whether it is within old's printed radius + new's radius + slack * max(1, |old|)."""
    a = mp.mpf(new.mid().str(40, radius=False))
    ra = mp.mpf(new.rad().str(5, radius=False))
    b, rb = old
    gap = abs(a - b)
    return gap, gap <= ra + rb + slack * max(1, abs(b))


def r1(sr):
    """(R1): {L: (n equal, Q_L(0) gap, ok, A3 gap, ok)} against the stored readings."""
    odd_old, even_old = stored_odd(sr.omega, sr.steep), stored_even(sr.omega, sr.steep)
    out = {}
    for L, d in sr.data.items():
        q0 = sr.plain(L, flint.arb(0))
        if L in ODD and L in odd_old:
            o = odd_old[L]
            out[L] = (o["n"] == d["n"],) + _close(q0, o["sub0"]) + _close(d["A3"], o["a3t"])
        elif L in EVEN and L in even_old:
            o = even_old[L]
            out[L] = (o["n"] == d["n"],) + _close(q0, o["sub"]) + _close(d["A3"], o["A"])
    return out


def case(omega, steep=(), prec=384, ks=KS, big=BIG_KS, channels=ODD + EVEN):
    """The checks (R1) to (R5) and the rows on the shared 2³P state at omega; prints as it goes, returns a dict."""
    t = time.time()
    print(f"== python he_2p_sub_rows.py {' '.join([str(omega)] + list(steep))}", flush=True)

    def show(L, d):
        extra = ""
        if "kpole" in d:
            extra = (f"; pole k_L = E - E_z = {d['kpole'].str(10)}, A_L = -c_L (z^T u)(z^T v)/N = {d['A'].str(6)}, "
                     f"residue ratios (R5) {', '.join(r.str(8) for r in d['ratio'])}")
        print(f"  {L} ({d['n']} functions; built in {d['seconds']:.1f} s): A3_N part {d['A3'].str(12)}, C_N part "
              f"{d['C'].str(10)}" + extra, flush=True)
    sr = SubRows(omega, steep, prec, channels, show)
    out = dict(omega=omega, steep=tuple(steep), E=sr.E, data=sr.data, rows=[], big=[])
    with sr._ctx():
        res = r1(sr)
        out["r1"] = res
        for L, (n_ok, g0, ok0, ga, oka) in res.items():
            print(f"  (R1) {L}: functions as stored {n_ok}; Q_L(0) |new - stored| {mp.nstr(g0, 3)} ({ok0}); A3_N part "
                  f"|new - stored| {mp.nstr(ga, 3)} ({oka})", flush=True)
        for L in sr.data:
            if L not in res:
                print(f"  (R1) {L}: no stored reading of these bases", flush=True)
        out["r3"] = {}
        for L in POLE_SHIFT:
            if L in sr.data:
                a = sr.residue_plain(L)
                out["r3"][L] = (sr.data[L]["A"], a)
                print(f"  (R3) {L}: A_L {sr.data[L]['A'].str(10)}, by plain solves at k_L -+ 1e-8 k_L "
                      f"{a.str(10)}, difference {(a - sr.data[L]['A']).str(3)}", flush=True)
        A3 = sum((d["A3"] for d in sr.data.values()), flint.arb(0))
        C = sum((d["C"] for d in sr.data.values()), flint.arb(0))
        out["A3"], out["C"] = A3, C
        print(f"  A3_N = {A3.str(12)} (T parts {sum((sr.data[L]['A3'] for L in ODD if L in sr.data), flint.arb(0)).str(10)},"
              f" W parts {sum((sr.data[L]['A3'] for L in EVEN if L in sr.data), flint.arb(0)).str(10)}); C_N = {C.str(10)}",
              flush=True)
        for name in ks:
            k = kval(name)
            r = sr.row(k)
            q = sum((p for p, _ in r.values()), flint.arb(0))
            qt = sum((r[L][0] for L in ODD if L in r), flint.arb(0))
            qw = sum((r[L][0] for L in EVEN if L in r), flint.arb(0))
            dmax = max([abs(p - dfl) for p, dfl in r.values() if dfl is not None] or [flint.arb(0)],
                       key=lambda x: x.mid())
            poles = sum((sr.pole(L, k) for L in POLE_SHIFT if L in sr.data), flint.arb(0))
            out["rows"].append(dict(k=name, q=q, qt=qt, qw=qw, dmax=dmax, poles=poles,
                                    parts={L: p for L, (p, _) in r.items()}))
            print(f"  k = {name}: -R_N/10 = {q.str(15)} (T {qt.str(12)}, W {qw.str(12)}); k R_N/10 = {(-k * q).str(12)};"
                  f" pole terms {poles.str(6)}; (R2) max |plain - deflated| {dmax.str(3)}; per channel "
                  + ", ".join(f"{L} {p.str(10)}" for L, (p, _) in r.items()), flush=True)
        for name in big:
            k = kval(name)
            q = sum((sr.plain(L, k) for L in sr.data), flint.arb(0))
            g = k * (-k * q - A3)
            out["big"].append(dict(k=name, g=g))
            print(f"  (R4) k = {name}: k (k R_N/10 - A3_N) = {g.str(12)}, minus C_N {(g - C).str(4)}", flush=True)
    out["seconds"] = time.time() - t
    print(f"  ({out['seconds']:.1f} s)", flush=True)
    return out


def plateau(omega, steep=(), prec=384, ks=("0", "1/100", "1/10", "1", "10")):
    """(R6): the direct form against these rows through appendix C's exact G3: for an exact state P_L3(k) = G3 k + F3 -
    Q(k), so P_N^dir(k) + Q_N(k) - G3 k should stay flat in k (at F3) where both forms have converged, which on the
    steep bases holds at small k (sections 69 to 72 at k = 0). P_N^dir from he_2p_pl3.PL3 (runs 51 and 52: the plain
    velocity sources b, with its own deflations), G3 from he_2p_g3.shared_state_g3 (exact on Phi), on the same bases;
    YPP18 appendix C's F3 on Phi (he_2p_pl3.PL3.f3_ypp) printed beside."""
    import he_2p_g3 as g3m
    import he_2p_pl3 as pl3
    t = time.time()
    print(f"== python he_2p_sub_rows.py plateau {' '.join([str(omega)] + list(steep))}", flush=True)
    sr = SubRows(omega, steep, prec)
    pl = pl3.PL3(omega, prec=prec, steep=steep)
    g3 = g3m.shared_state_g3(omega, prec, st=sr.st)["G3"]
    out = dict(omega=omega, steep=tuple(steep), G3=g3, F3=pl.f3_ypp(), rows=[])
    with sr._ctx():
        print(f"  G3 (exact on Phi) {g3.str(15)}; appendix C's F3 on Phi {out['F3'].str(15)}; built in "
              f"{time.time() - t:.1f} s", flush=True)
        for name in ks:
            k = kval(name)
            q = sum((sr.plain(L, k) for L in sr.data), flint.arb(0))
            pd = pl.value(k) if name != "0" else flint.arb(0)
            v = pd + q - g3 * k
            out["rows"].append(dict(k=name, pdir=pd, q=q, plateau=v))
            print(f"  (R6) k = {name}: P_N^dir {pd.str(12)}, -R_N/10 {q.str(12)}, P_N^dir - R_N/10 - G3 k = {v.str(12)}, "
                  f"minus appendix C's F3 {(v - out['F3']).str(4)}", flush=True)
    out["seconds"] = time.time() - t
    print(f"  ({out['seconds']:.1f} s)", flush=True)
    return out


def eig_trial(omega, steep=(), channels=("S",), prec=384, ks=("0", "1/10", "1", "100", "10000", "1000000")):
    """A pseudostate route, timed (run 60, after its second push): A = S^-1 H, FLINT's approximate eigen-decomposition of
    A (eig, algorithm "approx": midpoints, no error bounds), the real right eigenvectors S-normalized, and then
    Q_L(k) = c_L sum_n (r_n^T u)(r_n^T v) / ((lambda_n - E + k) N) at every k for O(n) each; against the plain solves
    of SubRows at the same k. Returns {L: dict(n, t_inv, t_eig, t_norm, t_solve, rows=[(k, eig, plain)])}."""
    sr = SubRows(omega, steep, prec, channels)
    out = {}
    print(f"== python he_2p_sub_rows.py eigtrial {omega} {','.join(channels)} {' '.join(steep)}".rstrip(), flush=True)
    with sr._ctx():
        for L in channels:
            d = sr.data[L]
            n = d["n"]
            t = time.time()
            A = d["S"].solve(d["H"])
            t1 = time.time()
            lam, Rm = A.eig(right=True, algorithm="approx")
            t2 = time.time()
            cols = []
            for j in range(n):
                r = flint.arb_mat([[Rm[i, j].real.mid()] for i in range(n)])
                r = r * (1 / (r.transpose() * d["S"] * r)[0, 0].sqrt())
                cols.append((lam[j].real.mid(), (r.transpose() * d["u"])[0, 0], (r.transpose() * d["v"])[0, 0]))
            t3 = time.time()
            rows = []
            for name in ks:
                k = kval(name)
                q = d["c"] * sum((cu * cv / (lv - sr.E + k) for lv, cu, cv in cols), flint.arb(0)) / sr.N
                rows.append((name, q, sr.plain(L, k)))
            tp = time.time()
            sr.plain(L, kval("1"))
            tp = time.time() - tp
            out[L] = dict(n=n, t_inv=t1 - t, t_eig=t2 - t1, t_norm=t3 - t2, t_solve=tp, rows=rows)
            dmax = max((abs((q - p).mid()) for _, q, p in rows), key=lambda x: x)
            rel = max((abs((q - p).mid()) / abs(p.mid()) for _, q, p in rows), key=lambda x: x)
            print(f"  {L} ({n} functions): S^-1 H {t1 - t:.1f} s, eig (approx) {t2 - t1:.1f} s, S-normalizing {t3 - t2:.1f} s; "
                  f"one plain solve {tp:.1f} s; at k = {', '.join(ks)}: max |eig - plain| {dmax.str(3, radius=False)}, max "
                  f"relative {rel.str(3, radius=False)}; Q_L(1) {rows[2][1].mid().str(15, radius=False)}" if len(rows) > 2
                  else "", flush=True)
    return out


def main(argv):
    if not argv:
        raise SystemExit(__doc__)
    if argv[0] == "eigtrial":
        eig_trial(int(argv[1]), tuple(argv[3:]), tuple(argv[2].split(",")))
        return
    if argv[0] == "plateau":
        plateau(int(argv[1]), tuple(argv[2:]))
        return
    case(int(argv[0]), tuple(argv[1:]))


if __name__ == "__main__":
    main(sys.argv[1:])
