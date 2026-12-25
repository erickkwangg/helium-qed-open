"""W3c (blind checker), run 51: P_L3(k) of the shared 2³P states assembled pointwise from its three pieces, with the ³Pᵒ
channel's own near-zero pole deflated, and the large-k rows read against the basis's own G3 and F3 (NOTES.md section 64).
Pointwise rows only: no integral over k, no QED number, no rule.

YPP18 v3 `eq:PL3c`, P_L3(k) = (k^2/10) [3 <T G T> - (5/2k) <L^2> - 2 <W G P>], G = (E - H - k)^-1, on a 2³P state, with the
pieces of runs 46 and 50 (sections 60 and 63):

    3 (k^2/10) <T G T> = (3k^2/10) sum_L w_L T_L(k),   T_L(k) = -b_L^T (H_L - (E - k) S_L)^-1 b_L / N,
                                                          w = 3/5, 2/3, 1 on ³Pᵒ, ³Dᵒ, ³Fᵒ (he_2p_t0.TWEIGHTS),
    -(5/2k)(k^2/10) <L^2> = -k/2   (<L^2> = 2, ypp18_eq30.py (D)),
    -2 (k^2/10) <W G P> = -(k^2/5) <W G P>   (he_2p_w.WChannels, the ³S channel's 2³S pole deflated),

b_L the velocity-form T+ sources (he_2p_odd.source_matrix, po_source_vector) on he_2p_t0.t_chan's odd bases (which hold
the length functions, so (T0) is exact on them), N = sum_j <Phi^j|Phi^j>, everything divided by pi^2.

The ³Pᵒ channel holds the 2³P state's own space (section 63, (T0p)): its lowest level s lies a little below E, at
k_p = E - E_low > 0, with c = s^T b small. Deflated as he_2p_pk.Channels deflates the 2³S pole:

    T_Po(k) = A_p/(k_p - k) + T_Po,smooth(k),   A_p = w_Po c^2 / N,
    T_Po,smooth(k) = -w_Po b_perp^T (M(k) + mu S s s^T S)^-1 b_perp / N,   b_perp = b - S s c.

For an exact state <Phi|T+ Phi> = 0, so the exact residue is zero; on a basis A_p/k_p stays of order 1e-3 (section 64).

Large k: splitting G = -1/k - (E - H)/k^2 + ..., k P_L3 = G3 k^2 + F3 k + O(1) with

    G3 = -(3/10) ||T||^2 - 1/2 + (1/5) <W.P>,   F3 = -(3/10) <T (E - H) T> + (1/5) <W (E - H) P>,

and on the bases the same pairings with S^-1 in place of the identity (G3_N, F3_N), as he_pl3.PL3.constants_N for 2³S:
||T||^2 -> sum_L w_L b^T S^-1 b / N, <T(E - H)T> -> sum_L w_L b^T S^-1 (E S - H) S^-1 b / N, and the same for W with
b_w and b_vel of the even channels. YPP18 appendix C prints F3 = <E - V - 1/(5r)> (uses H Phi = E Phi), on Phi
E + 4 <1/r1> - (6/5) <1/r> from the state's exact expectation values (Z = 2; states.solve_state's Q53 and Q7).

Checks printed: (a) deflated = plain solve in ³Pᵒ at k != k_p; (b) A_p read off plain solves at k_p -+ delta; (c) the k = 0
guard of the T part: for an exact state T+ = (i/2)[H, Q] gives T_L(0) = (1/2) w_L b^T S^-1 l / N, summed -(5/6)<r1^2 + r2^2>
by (T0); here per channel with the plain solve and with the deflated one; (d) k P_L3(k)/k^2 and (k P_L3 - G3_N k^2)/k at
large k against G3_N and F3_N.

Run:  python helium/checks/w3c/he_2p_pl3.py OMEGA ...      (the checks and rows on the shared 2³P states at these omega)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import he_2p_odd as odd  # noqa: E402
import he_2p_t0 as t0  # noqa: E402
import he_2p_w as hw  # noqa: E402
import po  # noqa: E402

KS = ("0", "1/10", "1", "10", "100", "1000", "10000")
ARB_KS = ("100", "1000", "10000", "100000")


def kval(name):
    return flint.arb(flint.fmpq(*[int(v) for v in (name.split("/") + ["1"])[:2]]))


class TChannels:
    """The T+ part of P_L3 for the shared 2³P state at omega: the odd channels ³Pᵒ, ³Dᵒ, ³Fᵒ on he_2p_t0.t_chan's bases,
    velocity and length sources, exact H and S, and the ³Pᵒ channel's own lowest level s deflated (arb, prec bits)."""

    def __init__(self, omega, prec=384, st=None, shift=Fraction(-2134, 1000), steep=()):
        from solver import lowest_eigenvalue
        from states import STATE_SETUPS, solve_state
        self.prec = prec
        self.st = st if st is not None else solve_state("2^3P", omega, prec=prec)
        chan = t0.t_chan(omega, STATE_SETUPS["2^3P"]["sets"], steep=steep)
        self.sizes = {L: len(b) for L, b in chan.items()}
        exact = {}
        for L, basis in chan.items():
            if L == "Po":
                H, S = po.build_matrices(basis, 2, sign=-1)
                n = len(self.st.basis)
                Bv, Bl = flint.fmpq_mat(len(basis), n), flint.fmpq_mat(len(basis), n)
                for j, f in enumerate(self.st.basis):
                    cv, cl = odd.po_source_vector(basis, f, "vel"), odd.po_source_vector(basis, f, "len")
                    for i in range(len(basis)):
                        Bv[i, j], Bl[i, j] = cv[i, 0], cl[i, 0]
            else:
                H, S = odd.fast_matrices(L, basis, 2)
                Bv, Bl = odd.source_matrix(L, basis, self.st.basis, "vel"), odd.source_matrix(L, basis, self.st.basis, "len")
            exact[L] = (H, S, Bv, Bl)
        with self._ctx():
            xa = flint.arb_mat([[v] for v in self.st.x])
            self.N, self.E = 6 * self.st.s, self.st.energy
            self.data = {}
            for L, (H, S, Bv, Bl) in exact.items():
                self.data[L] = dict(n=H.nrows(), H=flint.arb_mat(H), S=flint.arb_mat(S), b=flint.arb_mat(Bv) * xa,
                                    l=flint.arb_mat(Bl) * xa)
            d = self.data["Po"]
            Elow, u = lowest_eigenvalue(exact["Po"][0], exact["Po"][1], shift, prec=prec)
            s = u * (1 / (u.transpose() * d["S"] * u)[0, 0].sqrt())
            # as he_2p_pk.Channels: two inverse-iteration steps at the Rayleigh quotient minus a small offset, midpoints
            # kept (the deflation needs s^T b_perp = 0, which holds for any s by construction; check (a) measures the rest)
            for _ in range(2):
                rho = (s.transpose() * d["H"] * s)[0, 0] - flint.arb("1e-35")
                z = (d["H"] - rho * d["S"]).solve(d["S"] * s)
                s = z * (1 / (z.transpose() * d["S"] * z)[0, 0].sqrt())
                s = flint.arb_mat([[s[i, 0].mid()] for i in range(s.nrows())])
                s = s * (1 / (s.transpose() * d["S"] * s)[0, 0].sqrt())
            d["s"], d["Elow"] = s, (s.transpose() * d["H"] * s)[0, 0]
            self.kp = self.E - d["Elow"]
            d["c"] = (s.transpose() * d["b"])[0, 0]
            d["Ss"] = d["S"] * s
            d["bperp"] = d["b"] - d["Ss"] * d["c"]
            self.Ap = t0.TWEIGHTS["Po"] * d["c"] ** 2 / self.N

    def _ctx(self):
        class _C:
            def __enter__(s2):
                s2.old = flint.ctx.prec
                flint.ctx.prec = self.prec

            def __exit__(s2, *a):
                flint.ctx.prec = s2.old
        return _C()

    def plain(self, L, k):
        """T_L(k) = -w_L b^T (H - (E - k) S)^-1 b / N by a plain solve."""
        with self._ctx():
            d = self.data[L]
            M = d["H"] - (self.E - k) * d["S"]
            return -t0.TWEIGHTS[L] * (d["b"].transpose() * M.solve(d["b"]))[0, 0] / self.N

    def po_smooth(self, k, mu=1):
        """The ³Pᵒ channel's part without its own lowest level: -w_Po b_perp^T y(k) / N."""
        with self._ctx():
            d = self.data["Po"]
            M = d["H"] - (self.E - k) * d["S"] + mu * d["Ss"] * d["Ss"].transpose()
            return -t0.TWEIGHTS["Po"] * (d["bperp"].transpose() * M.solve(d["bperp"]))[0, 0] / self.N

    def total(self, k):
        """(pole part A_p/(k_p - k), smooth part): sum_L w_L T_L(k) = pole + smooth."""
        with self._ctx():
            smooth = self.po_smooth(k) + self.plain("Do", k) + self.plain("Fo", k)
            return self.Ap / (self.kp - k), smooth

    def mixed0(self, L):
        """(1/2) w_L b^T S^-1 l / N: T_L(0) of an exact state (T+ = (i/2)[H, Q])."""
        with self._ctx():
            d = self.data[L]
            return t0.TWEIGHTS[L] * (d["b"].transpose() * d["S"].solve(d["l"]))[0, 0] / (2 * self.N)

    def r2_identity(self):
        """(sum_L mixed0(L), -(5/6) <r1^2 + r2^2>): equal for any x by (T0) (he_2p_t0.py), since these bases hold the
        length functions; ties this object's sources, weights and N to run 50's exact identity."""
        with self._ctx():
            xa = flint.arb_mat([[v] for v in self.st.x])
            r2 = (xa.transpose() * flint.arb_mat(hw.r2sum_matrix(self.st.basis)) * xa)[0, 0] / self.N
            return sum((self.mixed0(L) for L in self.data), flint.arb(0)), -5 * r2 / 6

    def constants_N(self):
        """(sum_L w_L b^T S^-1 b / N, sum_L w_L b^T S^-1 (E S - H) S^-1 b / N): the basis's ||T||^2 and <T (E - H) T>."""
        with self._ctx():
            t2, th = flint.arb(0), flint.arb(0)
            for L, d in self.data.items():
                y = d["S"].solve(d["b"])
                t2 += t0.TWEIGHTS[L] * (d["b"].transpose() * y)[0, 0] / self.N
                th += t0.TWEIGHTS[L] * (y.transpose() * (self.E * d["S"] - d["H"]) * y)[0, 0] / self.N
            return t2, th


def w_constants_N(wc):
    """(sum_L W_L b_w^T S^-1 b_v / N, sum_L W_L b_w^T S^-1 (E S - H) S^-1 b_v / N) on he_2p_w.WChannels' bases."""
    with wc.ch._ctx():
        wp, wh = flint.arb(0), flint.arb(0)
        for L, d in wc.ch.data.items():
            yv, yw = d["S"].solve(d["b"]), d["S"].solve(d["bw"])
            wp += hw.WEIGHTS[L] * (d["bw"].transpose() * yv)[0, 0] / wc.N
            wh += hw.WEIGHTS[L] * (yw.transpose() * (wc.E * d["S"] - d["H"]) * yv)[0, 0] / wc.N
        return wp, wh


class PL3:
    """P_L3(k) of the shared 2³P state at omega, pointwise: T part (TChannels), L^2 part, W part (he_2p_w.WChannels)."""

    def __init__(self, omega, prec=384, steep=(), steep_w=None):
        """steep: the odd channels' steep ladder (he_2p_t0.t_chan); steep_w: the even channels' (he_2p_channels.chan_for),
        the same as steep when None (run 52)."""
        self.prec = prec
        self.wc = hw.WChannels(omega, prec=prec, steep=steep if steep_w is None else steep_w)
        self.tc = TChannels(omega, prec=prec, st=self.wc.ch.st, steep=steep)
        self.E, self.N = self.tc.E, self.tc.N

    def parts(self, k):
        """The three terms of P_L3(k) and the two pole parts: dict(T, L2, W, pole_T, pole_W), each of P_L3 itself
        (T and W include their pole parts)."""
        with self.tc._ctx():
            pt, st_ = self.tc.total(k)
            pw, sw = self.wc.total(k)
            k2 = k * k
            return dict(T=3 * k2 / 10 * (pt + st_), L2=-k / 2, W=-k2 / 5 * (pw + sw), pole_T=3 * k2 / 10 * pt,
                        pole_W=-k2 / 5 * pw)

    def value(self, k):
        p = self.parts(k)
        return p["T"] + p["L2"] + p["W"]

    def constants_N(self):
        """G3_N, F3_N and their parts (the basis's own large-k constants of k P_L3)."""
        t2, th = self.tc.constants_N()
        wp, wh = w_constants_N(self.wc)
        with self.tc._ctx():
            g3 = -3 * t2 / 10 - flint.arb(1) / 2 + wp / 5
            f3 = -3 * th / 10 + wh / 5
            return dict(G3=g3, F3=f3, T2=t2, TH=th, WP=wp, WH=wh)

    def f3_ypp(self):
        """YPP18 appendix C's F3 = <E - V - 1/(5r)> on Phi: E + 4 <1/r1> - (6/5) <1/r> (Z = 2)."""
        ex = self.tc.st.exact
        with self.tc._ctx():
            return self.E + 4 * ex["Q53"] - 6 * ex["Q7"] / 5


def report(omega, delta="1e-12"):
    t = time.time()
    p = PL3(omega)
    tc = p.tc
    out = dict(omega=omega, n_p=len(tc.st.basis), sizes=tc.sizes, E=p.E, kp=tc.kp, Ap=tc.Ap, c=tc.data["Po"]["c"],
               k0=p.wc.k0, Aw=p.wc.Aw, build=time.time() - t)
    with tc._ctx():
        dl = flint.arb(delta)
        side = [(tc.kp - k) * tc.plain("Po", k) for k in (tc.kp - dl, tc.kp + dl)]
        out["Ap_plain"] = (side[0] + side[1]) / 2
        out["guard0"] = {}
        for L in ("Po", "Do", "Fo"):
            out["guard0"][L] = dict(plain=tc.plain(L, flint.arb(0)), mixed=tc.mixed0(L))
        out["guard0"]["Po"]["smooth"] = tc.po_smooth(flint.arb(0))
        out["t0"] = tc.r2_identity()
        rows = []
        for name in KS + ARB_KS[3:]:
            k = kval(name)
            pole, smooth = tc.total(k)
            plainT = sum((tc.plain(L, k) for L in ("Po", "Do", "Fo")), flint.arb(0))
            parts = p.parts(k)
            rows.append(dict(k=name, T=pole + smooth, T_defl_minus_plain=pole + smooth - plainT, P=parts["T"] + parts["L2"]
                             + parts["W"], parts=parts))
        out["rows"] = rows
        out["const"] = p.constants_N()
        out["F3_ypp"] = p.f3_ypp()
    out["sec"] = time.time() - t
    return out


def print_report(o):
    with_ctx = flint.ctx.prec
    flint.ctx.prec = 384
    try:
        print(f"omega {o['omega']} (N_P {o['n_p']}; odd channels " + ", ".join(f"{L} {n}" for L, n in o["sizes"].items())
              + f"; E = {o['E'].str(15)}; build {o['build']:.1f} s)", flush=True)
        print(f"  ³Pᵒ own level: k_p = {o['kp'].str(6)}, c = s^T b = {o['c'].str(6)}, A_p = w_Po c^2/N = {o['Ap'].str(6)}, "
              f"A_p/k_p = {(o['Ap'] / o['kp']).str(6)}; (b) A_p from plain solves at k_p -+ 1e-12: {o['Ap_plain'].str(6)}",
              flush=True)
        print(f"  2³S pole of the W term: k0 = {o['k0'].str(12)}, A_w = {o['Aw'].str(12)}", flush=True)
        g = o["guard0"]
        tot_plain = sum((g[L]["plain"] for L in g), flint.arb(0))
        tot_mixed = sum((g[L]["mixed"] for L in g), flint.arb(0))
        tot_smooth = g["Po"]["smooth"] + g["Do"]["plain"] + g["Fo"]["plain"]
        for L in ("Po", "Do", "Fo"):
            line = (f"  (c) k = 0, {L}: plain solve {g[L]['plain'].str(12)}, (1/2) w b^T S^-1 l/N {g[L]['mixed'].str(12)}, "
                    f"plain - that {(g[L]['plain'] - g[L]['mixed']).str(4)}")
            if L == "Po":
                line += (f"; deflated {g[L]['smooth'].str(12)}, deflated - that {(g[L]['smooth'] - g[L]['mixed']).str(4)}")
            print(line, flush=True)
        print(f"  (c) k = 0, sum: plain {tot_plain.str(12)}, deflated {tot_smooth.str(12)}, identity value "
              f"{tot_mixed.str(12)}; plain - that {(tot_plain - tot_mixed).str(4)}, deflated - that "
              f"{(tot_smooth - tot_mixed).str(4)}", flush=True)
        if "t0" in o:
            m, r = o["t0"]
            print(f"  (T0) the identity value against -(5/6)<r1^2 + r2^2> = {r.str(15)}: difference {(m - r).str(3)}",
                  flush=True)
        c = o["const"]
        print(f"  basis constants: ||T||^2_N = {c['T2'].str(12)}, <W.P>_N = {c['WP'].str(12)}, G3_N = {c['G3'].str(12)}; "
              f"<T(E-H)T>_N = {c['TH'].str(12)}, <W(E-H)P>_N = {c['WH'].str(12)}, F3_N = {c['F3'].str(12)}; "
              f"appendix C's F3 = <E - V - 1/(5r)> on Phi: {o['F3_ypp'].str(12)}", flush=True)
        for r in o["rows"]:
            k = kval(r["k"])
            pp = r["parts"]
            line = (f"    k {r['k']:>6}: T sum {r['T'].str(12)} (deflated - plain {r['T_defl_minus_plain'].str(3)}); "
                    f"P_L3 = {r['P'].str(15)} [T {pp['T'].str(10)}, L2 {pp['L2'].str(6)}, W {pp['W'].str(10)}; "
                    f"pole parts T {pp['pole_T'].str(3)}, W {pp['pole_W'].str(6)}]")
            if r["k"] not in ("0",):
                kp3 = k * r["P"]
                line += (f"; k P_L3/k^2 - G3_N {(kp3 / (k * k) - c['G3']).str(5)}; (k P_L3 - G3_N k^2)/k - F3_N "
                         f"{((kp3 - c['G3'] * k * k) / k - c['F3']).str(5)}")
            print(line, flush=True)
        print(f"  ({o['sec']:.1f} s)", flush=True)
    finally:
        flint.ctx.prec = with_ctx


if __name__ == "__main__":
    for om in [int(a) for a in sys.argv[1:]]:
        print_report(report(om))
