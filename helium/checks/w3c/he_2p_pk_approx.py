"""he_2p_pk.Channels with the 2³S vector of the ³S channel refined by approximate solves (W3c run 85; NOTES.md
section 101). Blind to the lead (section 0). No integral over k, no QED number, no rule.

Why: he_2p_pk.Channels refines the ³S channel's lowest vector s by two inverse-iteration steps, each a ball solve of
(H - rho S) z = S s at rho = s^T H s - 1e-35. On the channel ladder r2xq at omega 4 (646 ³S functions, rungs 1.11 to
1.25 apart at the bottom; he_2p_pwf_gap.EXTRA) that ball solve finds the matrix singular to the precision (384 bits),
so run 84's P_pwf build stopped before any row (section 100). The step only refines an approximation: the code keeps
the midpoints of z right after the solve, and the deflation needs only s^T b_perp = 0, which holds for any s by
construction. So an approximate solve (FLINT's arb_mat.solve with algorithm="approx", as every row solve of he_2p_pwf
and he_2p_verk already is) serves the same purpose without the certificate the step never used.

he_2p_pk.py itself is not changed: rule HE2P-E3's row code (he_el3p_rows.py, through he_2p_sub_rows.py) and rule
HE2P-E2's (he_el2p_rows.py) import it, and NOTES.md asks that the code they call stay as it was pushed. This class
repeats Channels.__init__ with that one solve changed; the methods (plain, s_smooth, total, large_k_limit, p2_expect)
are inherited. tests/test_w3c_2p_pk_approx.py checks that both classes give the same k0, c, A and s on a small basis.
"""
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import he_2p_channels as hc  # noqa: E402
import he_2p_pk as pk  # noqa: E402


def refine(H, S, s, steps=2, shift="1e-35"):
    """Two inverse-iteration steps of he_2p_pk.Channels on the generalized problem (H, S), each by an approximate solve
    of (H - rho S) z = S s at rho = s^T H s - shift; midpoints kept and s^T S s = 1 after each step."""
    for _ in range(steps):
        rho = (s.transpose() * H * s)[0, 0] - flint.arb(shift)
        z = (H - rho * S).solve(S * s, algorithm="approx")      # the one change from he_2p_pk.Channels
        s = z * (1 / (z.transpose() * S * z)[0, 0].sqrt())
        s = flint.arb_mat([[s[i, 0].mid()] for i in range(s.nrows())])
        s = s * (1 / (s.transpose() * S * s)[0, 0].sqrt())
    return s


class Channels(pk.Channels):
    """he_2p_pk.Channels(omega, prec, extra, steep), with refine() in place of the ball-solve refinement of s."""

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
            s = refine(d["H"], d["S"], u * (1 / nrm.sqrt()))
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
