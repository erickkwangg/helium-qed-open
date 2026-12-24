"""W3c (blind checker), run 36: the nonrelativistic integrand P(k) of 2³P assembled from its three channels, with the 2³S pole
of the ³S channel deflated as run 35 derived (NOTES.md sections 48 and 49). Orientation and code checks only: no integral over
k, no QED number, no rule.

    P(k) = sum_L W_L P_L(k),   P_L(k) = <Psi_L|(E - H - k)^-1|Psi_L> / N = -b_L^T (H_L - (E - k) S_L)^-1 b_L / N,

with the channels, sources b_L (velocity form), weights W_L = 1/3, 1/2, 1/4 and N = sum_j <Phi^j|Phi^j> of he_2p_channels.py
(everything divided by pi^2). In the ³S channel the lowest state s (s^T S s = 1, energy E_s) lies below E: k0 = E - E_s > 0.
With c = s^T b and b_perp = b - S s c (s^T b_perp = 0),

    -b^T M(k)^-1 b = c^2/(k0 - k) - b_perp^T y(k),   M(k) = H - (E - k) S,   y(k) = (M(k) + mu S s s^T S)^-1 b_perp,

and y(k) is the same for any mu at k != k0 and has no pole (the s level is moved by mu). So
P(k) = A/(k0 - k) + P_smooth(k), A = W_S c^2 / N, the residue that run 35 computed as c^2 = |<2³S|P_z|2³P_z>|^2 on the
shared states (0.011 338 48 at omega 9). Checks printed: (a) at k != k0 the deflated form equals the plain solve; (b) A read off
plain solves at k0 -+ delta, ((k0 - k) P_S(k) averaged over the two sides, error O(delta^2)), equals W_S c^2/N; (c) P(0) is the
k = 0 guard of he_2p_channels.py (-3 for an exact state); (d) -k P(k) at large k tends to the basis's
sum_L W_L b_L^T S_L^-1 b_L / N, which is at most <P^2> = sum_L W_L |Psi_L|^2 / N (each source projected on its channel's
span); <P^2> = 2<T> + 2<p1.p2> comes from the state's own matrices (R3c's po_mpol.py for p1.p2), and the gap is the part
of the sources that the channel bases miss, the large-k part.

Run:  python helium/checks/w3c/he_2p_pk.py [omega ...]     (default 4 5 6)
      python helium/checks/w3c/he_2p_pk.py ladder OMEGA KAPPA,KAPPA,...   (the steep-ladder trial of NOTES.md section 49)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import he_2p_channels as hc  # noqa: E402

KS = ("0", "1/100", "k0", "1/10", "1", "10", "100", "1000", "10000")


class Channels:
    """The three channels of the shared 2³P state at omega, on bases containing its length functions (arb, prec bits)."""

    def __init__(self, omega, prec=384, extra=0, steep=()):
        from solver import lowest_eigenvalue
        from states import STATE_SETUPS, solve_state
        self.prec = prec
        sets = STATE_SETUPS["2^3P"]["sets"]
        self.st = solve_state("2^3P", omega, prec=prec)
        chan = hc.chan_for(omega, sets, extra, steep=steep)
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            xa = flint.arb_mat([[v] for v in self.st.x])
            self.N = 6 * self.st.s
            self.E = self.st.energy
            self.data = {}
            exact = {}
            for L, basis in chan.items():
                H, S = hc.channel_matrices(L, basis)
                exact[L] = (H, S)
                b = flint.arb_mat(hc.source_matrix(L, basis, self.st.basis, "vel")) * xa
                self.data[L] = dict(n=len(basis), H=flint.arb_mat(H), S=flint.arb_mat(S), b=b)
            d = self.data["S"]
            Es, u = lowest_eigenvalue(exact["S"][0], exact["S"][1], Fraction(-2176, 1000), prec=prec)
            nrm = (u.transpose() * d["S"] * u)[0, 0]
            s = u * (1 / nrm.sqrt())
            # solver.lowest_eigenvalue stops when the energy settles (tol 1e-40), which leaves the vector good to about
            # 1e-20 only; two inverse-iteration steps at the Rayleigh quotient minus 1e-35 (so that the ball solve
            # stays certified) make it good to about 1e-50 (c is first order in the vector's error).
            for _ in range(2):
                rho = (s.transpose() * d["H"] * s)[0, 0] - flint.arb("1e-35")
                z = (d["H"] - rho * d["S"]).solve(d["S"] * s)
                s = z * (1 / (z.transpose() * d["S"] * z)[0, 0].sqrt())
                # midpoints only: the near-singular solve widens the balls, and s is an approximation anyway (the
                # deflation needs s^T b_perp = 0, which holds for any s by construction; check (a) measures the rest)
                s = flint.arb_mat([[s[i, 0].mid()] for i in range(s.nrows())])
                s = s * (1 / (s.transpose() * d["S"] * s)[0, 0].sqrt())
            Es = (s.transpose() * d["H"] * s)[0, 0]
            d["s"], d["Es"] = s, Es
            self.k0 = self.E - Es
            d["c"] = (s.transpose() * d["b"])[0, 0]
            Ss = d["S"] * s
            d["Ss"] = Ss
            d["bperp"] = d["b"] - Ss * d["c"]
            self.A = hc.WEIGHTS["S"] * d["c"] ** 2 / self.N
        finally:
            flint.ctx.prec = old

    def _ctx(self):
        class _C:
            def __enter__(s2):
                s2.old = flint.ctx.prec
                flint.ctx.prec = self.prec

            def __exit__(s2, *a):
                flint.ctx.prec = s2.old
        return _C()

    def plain(self, L, k):
        """P_L(k) = -W_L b^T M(k)^-1 b / N by a plain solve."""
        with self._ctx():
            d = self.data[L]
            M = d["H"] - (self.E - k) * d["S"]
            return -hc.WEIGHTS[L] * (d["b"].transpose() * M.solve(d["b"]))[0, 0] / self.N

    def s_smooth(self, k, mu=1):
        """The ³S channel's pole-free part: -W_S b_perp^T y(k) / N, y from the shifted matrix."""
        with self._ctx():
            d = self.data["S"]
            M = d["H"] - (self.E - k) * d["S"] + mu * d["Ss"] * d["Ss"].transpose()
            y = M.solve(d["bperp"])
            return -hc.WEIGHTS["S"] * (d["bperp"].transpose() * y)[0, 0] / self.N

    def total(self, k, at_pole=False):
        """(pole part A/(k0 - k), or None when at_pole, and the smooth part): P(k) = pole + smooth."""
        with self._ctx():
            smooth = self.s_smooth(k) + self.plain("Pe", k) + self.plain("De", k)
            pole = None if at_pole else self.A / (self.k0 - k)
            return pole, smooth

    def p2_expect(self):
        """<P^2> = 2<T> + 2<p1.p2> of the 2³P state, exactly from its matrices (R3c's po_mpol.build_P: p1.p2 on po.py's
        functions, which are 6 times pstate.py's in its convention). Equals sum_L W_L |Psi_L|^2 / N; the basis's
        sum_L W_L b^T S^-1 b / N (large_k_limit) is at most this, and the gap is what the channels miss of the sources."""
        import po_mpol
        with self._ctx():
            M = flint.arb_mat(po_mpol.build_P(self.st.basis, sign=-1))
            xa = flint.arb_mat([[v] for v in self.st.x])
            mp = (xa.transpose() * M * xa)[0, 0] / (6 * self.st.s)
            return 2 * self.st.exact["T"] + 2 * mp, mp

    def large_k_limit(self):
        with self._ctx():
            tot = flint.arb(0)
            for L, d in self.data.items():
                tot += hc.WEIGHTS[L] * (d["b"].transpose() * d["S"].solve(d["b"]))[0, 0] / self.N
            return tot


def kval(name, k0):
    return k0 if name == "k0" else flint.arb(flint.fmpq(*[int(v) for v in (name.split("/") + ["1"])[:2]]))


def main(omegas=(4, 5, 6)):
    for om in omegas:
        t = time.time()
        ch = Channels(om)
        with ch._ctx():
            print(f"omega {om}: N_P {len(ch.st.basis)}, channel sizes "
                  + ", ".join(f"{L} {d['n']}" for L, d in ch.data.items())
                  + f"; E = {ch.E.str(15)}, E_s = {ch.data['S']['Es'].str(15)}, k0 = {ch.k0.str(12)}", flush=True)
            print(f"  residue A = W_S c^2 / N = {ch.A.str(12)}", flush=True)
            delta = flint.arb("1e-30")
            side = [(ch.k0 - k) * ch.plain("S", k) for k in (ch.k0 - delta, ch.k0 + delta)]
            print(f"  (b) A from plain solves at k0 -+ 1e-30: {((side[0] + side[1]) / 2).str(12)}; minus A: "
                  f"{((side[0] + side[1]) / 2 - ch.A).str(3)}", flush=True)
            for name in KS:
                k = kval(name, ch.k0)
                pole, smooth = ch.total(k, at_pole=(name == "k0"))
                line = f"  k = {name:>6s}: smooth part {smooth.str(15)}"
                if pole is not None:
                    tot = pole + smooth
                    plain = ch.plain("S", k) + ch.plain("Pe", k) + ch.plain("De", k)
                    line += f", P(k) = {tot.str(15)}, (a) minus the plain solves {(tot - plain).str(3)}"
                    if name not in ("0",):
                        line += f", -k P(k) = {(-k * tot).str(12)}"
                print(line, flush=True)
            lim = ch.large_k_limit()
            p2, mp = ch.p2_expect()
            print(f"  (d) sum_L W_L b^T S^-1 b / N (the basis's k -> infinity limit of -k P(k)): {lim.str(12)}; "
                  f"<P^2> = 2<T> + 2<p1.p2> = {p2.str(12)} (<p1.p2> = {mp.str(10)}); <P^2> minus the limit: "
                  f"{(p2 - lim).str(4)}  ({time.time() - t:.1f} s)", flush=True)


def ladder(omega, steep):
    """A trial outside any rule: the channels with steep pairs (kappa, 3/5) and (kappa, 2), kappa in steep (he_2p_channels.
    chan_for, after R3c's lk_he.basis_lk), against <P^2>: the gap <P^2> - sum_L W_L b^T S^-1 b / N, and -k P(k) at large k."""
    t = time.time()
    ch = Channels(omega, steep=steep)
    with ch._ctx():
        p2, _ = ch.p2_expect()
        lim = ch.large_k_limit()
        print(f"ladder trial, omega {omega}, steep {steep}: channel sizes "
              + ", ".join(f"{L} {d['n']}" for L, d in ch.data.items())
              + f"; <P^2> = {p2.str(12)}, sum_L W_L b^T S^-1 b / N = {lim.str(12)}, gap {(p2 - lim).str(4)}; "
              f"A = {ch.A.str(10)}  ({time.time() - t:.1f} s)", flush=True)
        for kk in ("100", "1000", "10000", "100000"):
            k = flint.arb(kk)
            pole, smooth = ch.total(k)
            print(f"  k = {kk:>6s}: -k P(k) = {(-k * (pole + smooth)).str(12)}, <P^2> - (-k P(k)) = "
                  f"{(p2 + k * (pole + smooth)).str(4)}", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["ladder"]:
        ladder(int(sys.argv[2]), sys.argv[3].split(","))
    else:
        args = [int(a) for a in sys.argv[1:]]
        main(tuple(args) if args else (4, 5, 6))
