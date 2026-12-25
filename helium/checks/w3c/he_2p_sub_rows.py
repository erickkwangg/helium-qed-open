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

The fast route (run 61, NOTES.md section 74): SubRows.fast takes Q_L(k) from FLINT's approximate solve (LU on midpoints,
no error bounds; about 4 times faster than the ball solve) with a dual correction that makes the value second order in
the solve's error, and SubRows(fast_build=True) builds the levels (level_fast) and the A3_N and C_N parts (a3c_fast) the
same way, so that no ball solve is made. Checked by (`fastcheck`) (F1) the fast values against the ball solves at every k
of the grid, deflated and plain, at 384 and 256 bits, and (F2) their times; (`buildcheck`) (F4) the fast build's parts
against the ball build's; (`fastrows`) the rows by the fast route alone, with (R1') the k = 0 values and the A3_N parts
against the stored readings; (`fasttime`) (F3) one ball solve against the fast values on large bases.

Run:  python helium/checks/w3c/he_2p_sub_rows.py OMEGA [KAPPA ...]   (the checks and rows on the shared 2³P state at
      OMEGA, both parities' bases with these steep rungs, e.g. 5 10 40 160 640 2560 for std5)
      python helium/checks/w3c/he_2p_sub_rows.py plateau OMEGA [KAPPA ...]   ((R6) on the same bases)
      python helium/checks/w3c/he_2p_sub_rows.py eigtrial OMEGA CHANNEL[,CHANNEL] [KAPPA ...]   (the pseudostate route,
          timed, against the plain solves)
      python helium/checks/w3c/he_2p_sub_rows.py fastcheck OMEGA [KAPPA ...]   ((F1), (F2))
      python helium/checks/w3c/he_2p_sub_rows.py buildcheck OMEGA [KAPPA ...]   ((F4))
      python helium/checks/w3c/he_2p_sub_rows.py fastrows OMEGA [KAPPA ...]   (the rows by the fast route, with (R1'))
      python helium/checks/w3c/he_2p_sub_rows.py fasttime OMEGA CHANNEL[,CHANNEL] [KAPPA ...]   ((F3), at k = 1)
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


def _approx_solve(M, B, fprec, prec):
    """FLINT's approximate solve of M X = B at fprec bits (midpoints, no error bounds), the context put back to prec."""
    flint.ctx.prec = fprec
    try:
        return M.solve(B, algorithm="approx")
    finally:
        flint.ctx.prec = prec


def _cols(*vs):
    n = vs[0].nrows()
    return flint.arb_mat([[v[i, 0] for v in vs] for i in range(n)])


def _col(X, j):
    return flint.arb_mat([[X[i, j]] for i in range(X.nrows())])


def level_fast(Ha, Sa, shift, prec, fprec, tol=flint.arb("1e-40"), max_iter=60):
    """level() by approximate solves (run 61, NOTES.md section 74): the inverse of Ha - shift Sa by one approximate solve
    with the identity as right-hand side (fprec bits), the inverse iteration of solver.lowest_eigenvalue on midpoints
    (start all ones, max-norm scaling, Rayleigh quotient, tol 1e-40, at most 60 steps), then level()'s two refinement
    steps at the Rayleigh quotient minus 1e-35 by approximate solves; S-normalized, midpoints: (E_z, z)."""
    n = Ha.nrows()
    eye = flint.arb_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])
    inv = _approx_solve(Ha - flint.arb(flint.fmpq(shift.numerator, shift.denominator)) * Sa, eye, fprec, prec)
    x = flint.arb_mat([[1] for _ in range(n)])
    energy = None
    for _ in range(max_iter):
        y = (inv * (Sa * x)).mid()
        norm = max(abs(y[i, 0]) for i in range(n))
        x = flint.arb_mat([[(y[i, 0] / norm).mid()] for i in range(n)])
        new = ((x.transpose() * Ha * x)[0, 0] / (x.transpose() * Sa * x)[0, 0]).mid()
        if energy is not None and abs(new - energy) < tol:
            energy = new
            break
        energy = new
    z = x * (1 / (x.transpose() * Sa * x)[0, 0].sqrt())
    for _ in range(2):
        rho = (z.transpose() * Ha * z)[0, 0] - flint.arb("1e-35")
        y = _approx_solve(Ha - rho * Sa, Sa * z, fprec, prec)
        z = y * (1 / (y.transpose() * Sa * y)[0, 0].sqrt())
        z = flint.arb_mat([[z[i, 0].mid()] for i in range(z.nrows())])
        z = z * (1 / (z.transpose() * Sa * z)[0, 0].sqrt())
    return (z.transpose() * Ha * z)[0, 0], z


def a3c_fast(d, E, N, fprec, prec):
    """A3_N's and C_N's parts of one channel by one approximate solve with S and the right-hand sides v, u (run 61):
    A3 = -c [u^T x + y^T (v - S x)] / N (dual-corrected as in SubRows.fast), C = c y^T (H - E S) x / N (first order in
    the solve's errors); (A3, est, C), est = |c y^T (v - S x)| / N."""
    same = d["u"] is d["v"]
    X = _approx_solve(d["S"], d["v"] if same else _cols(d["v"], d["u"]), fprec, prec)
    x = X if same else _col(X, 0)
    y = x if same else _col(X, 1)
    corr = (y.transpose() * (d["v"] - d["S"] * x))[0, 0]
    a3 = (-d["c"] * ((d["u"].transpose() * x)[0, 0] + corr) / N).mid()
    c = (d["c"] * (y.transpose() * (d["H"] - E * d["S"]) * x)[0, 0] / N).mid()
    return a3, abs(d["c"] * corr / N).mid(), c


class SubRows:
    """The six channels' parts of Q_N(k) = -R_N(k)/10 on the shared 2³P state at omega (arb, prec bits). With fast
    (run 61), the levels by level_fast and the A3_N and C_N parts by approximate solves with S (fprec bits; A3_N
    dual-corrected as in fast(), C_N to first order), so that no ball solve is made in the build."""

    def __init__(self, omega, steep=(), prec=384, channels=ODD + EVEN, show=None, fast_build=False, fprec=None):
        import he_2p_channels as hc
        import he_2p_t0 as t0
        from states import STATE_SETUPS, solve_state
        self.omega, self.steep, self.prec = omega, tuple(steep), prec
        self.fast_build, fprec = fast_build, fprec or prec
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
                    if fast_build:
                        Ez, z = level_fast(d["H"], d["S"], POLE_SHIFT[L], prec, fprec)
                    else:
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
                if fast_build:
                    d["A3"], d["A3est"], d["C"] = a3c_fast(d, self.E, self.N, fprec, prec)
                else:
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

    def fast(self, L, k, deflated=True, fprec=None):
        """Q_L(k) by FLINT's approximate solve (run 61, NOTES.md section 74): arb_mat.solve(algorithm="approx"), LU on
        midpoints at fprec bits (default self.prec) with no error bounds, about 4 times faster than the ball solve of
        plain() and smooth(). One solve with the two right-hand sides v and u gives x ~ M^-1 v and y ~ M^-1 u (u = v in
        the odd channels: y = x), and the dual-corrected value

            J = u^T x + y^T (v - M x),   the residual v - M x in balls at self.prec bits,

        equals u^T M^-1 v up to -e_y^T M e_x (M symmetric; e_x, e_y the solve's errors): second order in them. With
        deflated (³Pᵒ and ³S) the same on M + S z z^T S with u_perp, v_perp, plus the pole term A_L/(k_L - k), as in
        smooth(). Returns (Q_L, est), both midpoints: est = |c_L y^T (v - M x)| / N, the first-order term the correction
        removed, an indicator of the uncorrected solve's error (not a bound)."""
        fprec = fprec or self.prec
        with self._ctx():
            d = self.data[L]
            M = d["H"] - (self.E - k) * d["S"]
            u, v, pole = d["u"], d["v"], flint.arb(0)
            same = d["u"] is d["v"]
            if deflated and L in POLE_SHIFT:
                M = M + d["Sz"] * d["Sz"].transpose()
                u, v, pole = d["uperp"], d["vperp"], d["A"] / (d["kpole"] - k)
            n = d["n"]
            B = v if same else flint.arb_mat([[v[i, 0], u[i, 0]] for i in range(n)])
            flint.ctx.prec = fprec
            try:
                X = M.solve(B, algorithm="approx")
            finally:
                flint.ctx.prec = self.prec
            x = X if same else flint.arb_mat([[X[i, 0]] for i in range(n)])
            y = x if same else flint.arb_mat([[X[i, 1]] for i in range(n)])
            corr = (y.transpose() * (v - M * x))[0, 0]
            q = pole + d["c"] * ((u.transpose() * x)[0, 0] + corr) / self.N
            return q.mid(), abs(d["c"] * corr / self.N).mid()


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


def fast_check(omega, steep=(), prec=384, fprecs=(384, 256), ks=KS, channels=ODD + EVEN):
    """(F1) and (F2) (run 61): SubRows.fast against the ball solves at every k of ks, channel by channel, at each fprec:
    the deflated fast value (³Pᵒ and ³S) against pole() + smooth(), the plain fast value against plain(), and the times
    of the ball plain solves and of the fast values (deflated ones; the plain fast values in ³Pᵒ and ³S not timed). Returns dict(rows=[dict(k, q, parts={L: (plain, {fprec: (deflated, est, plain_fast)})})], times)."""
    print(f"== python he_2p_sub_rows.py fastcheck {' '.join([str(omega)] + list(steep))} (fprec "
          f"{', '.join(map(str, fprecs))})", flush=True)
    t0 = time.time()
    sr = SubRows(omega, steep, prec, channels)
    print(f"  built in {time.time() - t0:.1f} s; functions " + ", ".join(f"{L} {d['n']}" for L, d in sr.data.items()),
          flush=True)
    times = {L: {"ball": 0.0, **{fp: 0.0 for fp in fprecs}} for L in sr.data}
    out = dict(omega=omega, steep=tuple(steep), rows=[], times=times)
    # per fprec: relative |fast - ball| deflated (against the ball deflated value) and plain, and the relative est;
    # "ball": the ball deflated value against the ball plain one ((R2) of case(), relative)
    worst = {"ball": 0.0, **{fp: [0.0, 0.0, 0.0] for fp in fprecs}}
    with sr._ctx():
        for name in ks:
            k = kval(name)
            parts = {}
            for L in sr.data:
                t = time.time()
                p = sr.plain(L, k)
                times[L]["ball"] += time.time() - t
                pm = p.mid()
                scale = max(abs(pm), flint.arb("1e-30"))
                dball = (sr.pole(L, k) + sr.smooth(L, k)).mid() if L in POLE_SHIFT else pm
                worst["ball"] = max(worst["ball"], float((abs(dball - pm) / scale).mid()))
                got = {}
                for fp in fprecs:
                    t = time.time()
                    q, est = sr.fast(L, k, fprec=fp)
                    times[L][fp] += time.time() - t
                    qp = sr.fast(L, k, deflated=False, fprec=fp)[0] if L in POLE_SHIFT else q
                    got[fp] = (q, est, qp)
                    for j, (val, ref) in enumerate(((q, dball), (qp, pm), (est, 0))):
                        worst[fp][j] = max(worst[fp][j], float((abs(val - ref) / scale).mid()))
                parts[L] = (p, got)
            qsum = sum((p for p, _ in parts.values()), flint.arb(0))
            fsum = {fp: sum((g[fp][0] for _, g in parts.values()), flint.arb(0)) for fp in fprecs}
            out["rows"].append(dict(k=name, q=qsum, fast=fsum, parts=parts))
            print(f"  k = {name}: -R_N/10 ball {qsum.str(15)}; fast - ball "
                  + ", ".join(f"{fp} bits {(fsum[fp] - qsum.mid()).mid().str(3, radius=False)}" for fp in fprecs),
                  flush=True)
    print(f"  ball deflated against ball plain ((R2), ³Pᵒ and ³S): max relative {worst['ball']:.2e}", flush=True)
    for fp in fprecs:
        w = worst[fp]
        print(f"  fprec {fp}: max relative |fast - ball| per channel: deflated {w[0]:.2e} (against the ball deflated "
              f"values), plain {w[1]:.2e}; max relative indicator est {w[2]:.2e}", flush=True)
    out["worst"] = worst
    for L, tm in times.items():
        print(f"  {L} ({sr.data[L]['n']} functions): {len(ks)} ball solves {tm['ball']:.1f} s; fast values "
              + ", ".join(f"{fp} bits {tm[fp]:.1f} s" for fp in fprecs), flush=True)
    tot = {key: sum(tm[key] for tm in times.values()) for key in ["ball"] + list(fprecs)}
    print(f"  all channels: ball {tot['ball']:.1f} s; fast " + ", ".join(f"{fp} bits {tot[fp]:.1f} s" for fp in fprecs)
          + f" ({time.time() - t0:.1f} s in all)", flush=True)
    out["total"] = tot
    return out


def build_check(omega, steep=(), prec=384, fprecs=(384, 256), channels=ODD + EVEN):
    """(F4) (run 61): the fast build's parts against the ball build's, on one ball-built SubRows: per channel A3_N's and
    C_N's parts by a3c_fast, and in ³Pᵒ and ³S the level by level_fast (E_z, k_L, A_L and |z_fast - z| in S's norm),
    at each fprec, timed against the ball build's own parts (not timed separately there)."""
    print(f"== python he_2p_sub_rows.py buildcheck {' '.join([str(omega)] + list(steep))} (fprec "
          f"{', '.join(map(str, fprecs))})", flush=True)
    t0 = time.time()
    sr = SubRows(omega, steep, prec, channels)
    print(f"  ball build {time.time() - t0:.1f} s", flush=True)
    out = {}
    with sr._ctx():
        for L, d in sr.data.items():
            res = {}
            for fp in fprecs:
                t = time.time()
                a3, est, c = a3c_fast(d, sr.E, sr.N, fp, prec)
                r = dict(a3=float((abs(a3 - d["A3"].mid()) / abs(d["A3"].mid())).mid()),
                         c=float((abs(c - d["C"].mid()) / abs(d["C"].mid())).mid()),
                         est=float((est / abs(d["A3"].mid())).mid()))
                if L in POLE_SHIFT:
                    ez, z = level_fast(d["H"], d["S"], POLE_SHIFT[L], prec, fp)
                    dz = z - d["z"] if (z.transpose() * d["Sz"])[0, 0] > 0 else z + d["z"]
                    cu, cv = (z.transpose() * d["u"])[0, 0], (z.transpose() * d["v"])[0, 0]
                    a = -d["c"] * cu * cv / sr.N
                    r.update(ez=float(abs(ez - d["Ez"]).mid()), dz=float(((dz.transpose() * d["S"] * dz)[0, 0]).sqrt().mid()),
                             kpole=float((abs((sr.E - ez) - d["kpole"]) / d["kpole"]).mid()),
                             A=float((abs(a - d["A"]) / abs(d["A"])).mid()))
                r["seconds"] = time.time() - t
                res[fp] = r
            out[L] = res
            print(f"  {L} ({d['n']} functions): " + "; ".join(
                f"{fp} bits ({res[fp]['seconds']:.1f} s): A3 part rel {res[fp]['a3']:.2e} (est {res[fp]['est']:.2e}), C "
                f"part rel {res[fp]['c']:.2e}" + (f", E_z {res[fp]['ez']:.2e}, |dz|_S {res[fp]['dz']:.2e}, k_L rel "
                                                    f"{res[fp]['kpole']:.2e}, A_L rel {res[fp]['A']:.2e}"
                                                    if L in POLE_SHIFT else "") for fp in fprecs), flush=True)
    print(f"  ({time.time() - t0:.1f} s in all)", flush=True)
    return out


def fast_rows(omega, steep=(), prec=384, fprec=384, ks=KS, channels=ODD + EVEN):
    """The rows by the fast route only (run 61): SubRows with fast_build, then SubRows.fast (deflated in ³Pᵒ and ³S) at
    every k of ks; (R1') the k = 0 values and A3_N parts against the stored readings of the same bases where they exist
    (he_2p_sub_fast.agree's rule, as r1()). No ball solve. Returns dict(A3, C, rows=[dict(k, q, qt, qw, est, parts)])."""
    t0 = time.time()
    print(f"== python he_2p_sub_rows.py fastrows {' '.join([str(omega)] + list(steep))} (fprec {fprec})", flush=True)

    def show(L, d):
        extra = ""
        if "kpole" in d:
            extra = f"; pole k_L {d['kpole'].str(10)}, A_L {d['A'].str(6)}"
        print(f"  {L} ({d['n']} functions; built in {d['seconds']:.1f} s): A3_N part {d['A3'].str(12)} (est "
              f"{d['A3est'].str(3, radius=False)}), C_N part {d['C'].str(10)}" + extra, flush=True)
    sr = SubRows(omega, steep, prec, channels, show, fast_build=True, fprec=fprec)
    out = dict(omega=omega, steep=tuple(steep), rows=[], r1={})
    odd_old, even_old = stored_odd(omega, steep), stored_even(omega, steep)
    with sr._ctx():
        A3 = sum((d["A3"] for d in sr.data.values()), flint.arb(0))
        C = sum((d["C"] for d in sr.data.values()), flint.arb(0))
        out["A3"], out["C"] = A3, C
        print(f"  A3_N = {A3.str(12)} (T parts {sum((sr.data[L]['A3'] for L in ODD if L in sr.data), flint.arb(0)).str(10)}"
              f", W parts {sum((sr.data[L]['A3'] for L in EVEN if L in sr.data), flint.arb(0)).str(10)}); C_N = "
              f"{C.str(10)}; built in {time.time() - t0:.1f} s", flush=True)
        for name in ks:
            t = time.time()
            k = kval(name)
            parts = {L: sr.fast(L, k) for L in sr.data}
            q = sum((p for p, _ in parts.values()), flint.arb(0))
            qt = sum((parts[L][0] for L in ODD if L in parts), flint.arb(0))
            qw = sum((parts[L][0] for L in EVEN if L in parts), flint.arb(0))
            est = max((e for _, e in parts.values()), key=lambda x: x.mid())
            out["rows"].append(dict(k=name, q=q, qt=qt, qw=qw, est=est, parts=parts))
            print(f"  k = {name}: -R_N/10 = {q.str(15)} (T {qt.str(12)}, W {qw.str(12)}); k R_N/10 = {(-k * q).str(12)};"
                  f" max est {est.str(3, radius=False)}; per channel " + ", ".join(f"{L} {p.str(10)}" for L, (p, _) in
                                                                                    parts.items())
                  + f" ({time.time() - t:.1f} s)", flush=True)
            if name == "0":
                for L, (p, _) in parts.items():
                    if L in ODD and L in odd_old:
                        o = odd_old[L]
                        out["r1"][L] = (o["n"] == sr.data[L]["n"],) + _close(p, o["sub0"]) + _close(sr.data[L]["A3"],
                                                                                                    o["a3t"])
                    elif L in EVEN and L in even_old:
                        o = even_old[L]
                        out["r1"][L] = (o["n"] == sr.data[L]["n"],) + _close(p, o["sub"]) + _close(sr.data[L]["A3"],
                                                                                                   o["A"])
                for L, (n_ok, g0, ok0, ga, oka) in out["r1"].items():
                    print(f"  (R1') {L}: functions as stored {n_ok}; Q_L(0) |fast - stored| {mp.nstr(g0, 3)} ({ok0}); "
                          f"A3_N part |fast - stored| {mp.nstr(ga, 3)} ({oka})", flush=True)
    out["seconds"] = time.time() - t0
    print(f"  ({out['seconds']:.1f} s)", flush=True)
    return out


def fast_time(omega, steep=(), channels=("Po",), k="1", prec=384, fprecs=(384, 256)):
    """(F3) (run 61): on the large bases, one ball solve against the fast values at one k, timed, per channel."""
    print(f"== python he_2p_sub_rows.py fasttime {omega} {','.join(channels)} {' '.join(steep)} (k = {k})".rstrip(),
          flush=True)
    t0 = time.time()
    sr = SubRows(omega, steep, prec, channels)
    out = {}
    with sr._ctx():
        kk = kval(k)
        for L in channels:
            d = sr.data[L]
            t = time.time()
            p = sr.plain(L, kk)
            tb = time.time() - t
            res = {}
            for fp in fprecs:
                t = time.time()
                q, est = sr.fast(L, kk, deflated=False, fprec=fp)
                res[fp] = (q, est, time.time() - t)
            out[L] = dict(n=d["n"], ball=p, t_ball=tb, fast=res)
            print(f"  {L} ({d['n']} functions; built in {d['seconds']:.1f} s): ball solve {tb:.1f} s, Q_L({k}) "
                  f"{p.str(15)}; fast (plain) " + "; ".join(
                      f"{fp} bits {res[fp][2]:.1f} s, fast - ball {(res[fp][0] - p.mid()).mid().str(3, radius=False)}, "
                      f"est {res[fp][1].str(3, radius=False)}" for fp in fprecs), flush=True)
    print(f"  ({time.time() - t0:.1f} s in all)", flush=True)
    return out


def main(argv):
    if not argv:
        raise SystemExit(__doc__)
    if argv[0] == "fastcheck":
        fast_check(int(argv[1]), tuple(argv[2:]))
        return
    if argv[0] == "fastrows":
        fast_rows(int(argv[1]), tuple(argv[2:]))
        return
    if argv[0] == "buildcheck":
        build_check(int(argv[1]), tuple(argv[2:]))
        return
    if argv[0] == "fasttime":
        fast_time(int(argv[1]), tuple(argv[3:]), tuple(argv[2].split(",")))
        return
    if argv[0] == "eigtrial":
        eig_trial(int(argv[1]), tuple(argv[3:]), tuple(argv[2].split(",")))
        return
    if argv[0] == "plateau":
        plateau(int(argv[1]), tuple(argv[2:]))
        return
    case(int(argv[0]), tuple(argv[1:]))


if __name__ == "__main__":
    main(sys.argv[1:])
