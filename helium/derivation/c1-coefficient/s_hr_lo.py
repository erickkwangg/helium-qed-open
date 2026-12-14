"""H2 run 3: leading-order S_HR = <H_R' (E0 - H0)'^-1 H_R> and the check of c0^(7,1) against YPP23 (exploratory, D-003).

S_HR is the second-order term of YPP23 eq:3 (arXiv:2211.17062v1, helike_ma7_4.tex, line 230): 2 <H_R' 1/(E0-H0)' H_R>
inside (1/3 pi)[...], with (lines 323-336)
    H_R |phi> = [-(1/2)(E - V)^2 - (Z/4) sum_a r_a.grad_a/r_a^3 + (1/4) lap_1 lap_2 + orbit-orbit] |phi>,
    H_R'|phi> = -2 Z sum_a (r_a.grad_a / r_a^3) |phi>        (both act on the ket).
Z-scaled: S_HR = Z^6 (S0 + S1/Z + ...). c1^(7,1) needs S1 (next run); this script computes S0, the leading order,
which enters c0^(7,1). The orbit-orbit term is one order down and does not enter S0.

Reading (a judgment, stated so it can be checked): H_R and H_R' are defined only by their action on the
eigenstate, so the matrix element is <H_R' phi| R |H_R phi>, both acting on phi (H_R' replaces the Hermitian
4 pi Z delta^3 acting on the bra). With H_R' acting on the intermediate state R H_R phi instead, the sum diverges
logarithmically: R H_R phi ~ -(1/2) ln r at the nucleus (h_R phi ~ -phi(0)/(4 r^2) there), and r^-2 d/dr of it
is not integrable. A first version of this script did that and grew with the basis (9.3, 11.3 at 16 and 36
functions).
Method: the same exact rational channel basis as pair_function.py. h' and h_R keep each electron's l, so only the
state's own channel enters. With s_i = <chi_i|psi0>, b_i = <chi_i|h_R|psi0> - <h_R>_0 s_i (projected), a_i =
<chi_i|h' psi0>, and M = (H0 - E0) + |psi0><psi0|/N0 on the basis: x = M^-1 b (so <psi0|x> = 0, asserted) and
S0 = -a.x / N0 (R0 = (E0 - H0)'^-1 = -(H0 - E0)'^-1). Exact for each basis; the limit is an ESTIMATE. The operators
are singular at the nucleus (h_R psi0 and h' psi0 ~ 1/r^2 there), so convergence is slow; the table shows it.

Check: c0^(7,1) = the Z^6 coefficient of eq:3 with the exact leading-order values (c1_parts.leading_values(),
pair_function.py's A_0, Q24_0, and run 3's Q51_0 and Qt57_0) and S0, against YPP23 Table 2's c0^(7,1) = 1.913246
(2^3S; S5/S6 checked transcription in helium/allorder-crosscheck/data/YPP23_table2_malpha7_coefficients.csv).
For the 2^3P centroid, Table 2's 2^3P_0 and 2^3P_2 values are combined as (c0(P_0) + 2 c0(P_2))/3 (a judgment,
explained at C0_TABLE2).
"""

import argparse
import pathlib
import sys
import time

import sympy as sp
from flint import fmpq, fmpq_mat

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c1_first_order as c1fo  # noqa: E402
import gradient_pair_lo as gp  # noqa: E402
import pair_function as pf  # noqa: E402

ONE = pf.ONE
EPS0 = fmpq(-5, 8)
HP = [(fmpq(-4), ("rdr", -2), ONE)]  # h' = -2 sum_a r_a^-2 d/dr_a, per-electron form times 2
HR0 = [(-EPS0 * EPS0 / 2, ONE, ONE), (-2 * EPS0, pf.P_(-1), ONE), (fmpq(-1), pf.P_(-2), ONE),
       (fmpq(-1), pf.P_(-1), pf.P_(-1)), (fmpq(-1, 2), ("rdr", -2), ONE), (fmpq(1, 4), ("p2", 0), ("p2", 0))]
E4_0 = {"3S": fmpq(-21, 128), "3P": fmpq(-55, 384)}
# YPP23 Table 2 c0^(7,1) (checked transcription, S5/S6): 2^3S 1.913246; 2^3P_0 1.705367; 2^3P_2 1.695420.
# 2^3P centroid (judgment): eq:27 is one-electron, c0 = (1/pi)[A61(1s) + A61(2p_j)/8]; 3P_0 = (1s 2p_1/2) and
# 3P_2 = (1s 2p_3/2) at leading order, and the 3P J-centroid of a one-electron operator on the 2p electron is the
# (2j+1)-weighted 2p_j average (its j-dependent, spin-orbit-like part has zero trace over the 3P term), so
# c0(centroid) = (1/3) c0(3P_0) + (2/3) c0(3P_2).
C0_TABLE2 = {"3S": 1.913246, "3P": (1.705367 + 2 * 1.695420) / 3}


def s0_for_basis(state, n, e):
    ch = pf.Channel(state)
    B = ch.basis(n, n, e)
    N0 = ch.form("ovl", ch.psi0, ch.psi0)
    hr_mean = ch.form("op", ch.psi0, ch.psi0, HR0) / N0
    assert hr_mean == E4_0[state], hr_mean  # <h_R>_0 = E4_0 (route B of breit_first_order.py)
    m = len(B)
    s = [ch.form("ovl", b, ch.psi0) for b in B]
    bvec = [ch.form("op", b, ch.psi0, HR0) - hr_mean * s[i] for i, b in enumerate(B)]
    avec = [ch.form("op", b, ch.psi0, HP) for b in B]  # <chi_i|h' psi0>: h' acts on the eigenstate (see docstring)
    M = fmpq_mat(m, m)
    for i in range(m):
        for j in range(i, m):
            v = ch.form("h0", B[i], B[j]) - ch.E0 * ch.form("ovl", B[i], B[j]) + s[i] * s[j] / N0
            M[i, j] = v
            M[j, i] = v
    x = M.solve(fmpq_mat(m, 1, bvec))
    assert sum((x[i, 0] * s[i] for i in range(m)), fmpq(0)) == 0
    return -sum((avec[i] * x[i, 0] for i in range(m)), fmpq(0)) / N0, m


def c0_known(state):
    """Z^6 coefficient of eq:3 with exact leading values; S_HR_0 kept as a symbol."""
    c1, x0, x1 = c1fo.z5_coefficient_symbolic()
    cp = c1fo.cp
    sub = {s: cp.Z ** cp.DIM[s] * x0[s] for s in cp.SYMS}
    c0 = sp.expand(cp.E71.subs(sub, simultaneous=True)).coeff(cp.Z, 6)
    st = "S" if state == "3S" else "P"
    vals = {x0[s]: v for s, v in cp.leading_values()[st].items()}
    for (st_, sym), (a0, _est, _u) in c1fo.read_pair_function_output().items():
        if st_ == st:
            vals[x0[sym]] = a0
    vals[x0[cp.Q24]] = gp.expectation(state, gp.k_q24)
    vals[x0[cp.Q51]] = sp.Integer(0) if state == "3S" else sp.Rational(1, 16)
    vals[x0[cp.Qt57]] = 4 * sp.log(2) - (sp.Rational(67, 16) if state == "3S" else sp.Rational(191, 48))
    expr = sp.expand(c0.subs(vals))
    free = expr.free_symbols
    assert free == {x0[cp.S_HR]}, free
    coef = expr.coeff(x0[cp.S_HR], 1)
    return sp.nsimplify(expr - coef * x0[cp.S_HR]), coef


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    print("H2 run 3: leading-order S_HR (Z^6 coefficient S0) in the state's channel, and c0^(7,1). Exploratory (D-003).")
    for state in ("3S", "3P"):
        known, coef = c0_known(state)
        print(f"== {state} ==")
        print(f"  c0^(7,1) = {float(known):.9f} + {sp.nsimplify(coef, [sp.pi])} * S_HR_0  (exact leading values)")
        if state in C0_TABLE2:
            implied = (C0_TABLE2[state] - float(known)) / float(coef)
            what = "c0^(7,1)" if state == "3S" else "c0^(7,1) centroid (c0(3P_0) + 2 c0(3P_2))/3"
            print(f"  YPP23 Table 2 {what} = {C0_TABLE2[state]:.6f} requires S_HR_0 = {implied:.6f} (a target, not a result)")
        bases = [(4, 0), (6, 0)] if args.quick else ([(8, 0), (12, 0), (16, 0), (20, 0), (20, 10)] if state == "3S"
                                                     else [(8, 4), (12, 6), (16, 8), (20, 10)])
        vals = []
        for n, e in bases:
            t0 = time.time()
            v, m = s0_for_basis(state, n, e)
            vals.append(float(v))
            print(f"    basis {(n, e)}: {m} functions, S_HR_0 = {float(v):.10f}  [{time.time() - t0:.0f} s]")
            sys.stdout.flush()
        c0v = float(known) + float(coef) * vals[-1]
        print(f"  S_HR_0 (largest basis) = {vals[-1]:.8f}; c0^(7,1) with it = {c0v:.6f}")
        if not args.quick:
            # model (a judgment): S(n) = S_inf + c/n + d/n^2 on the n x n bases without the extra block
            pts = [(b[0], v) for b, v in zip(bases, vals) if b[1] == (0 if state == "3S" else b[0] // 2)][-3:]
            n_, v_ = zip(*pts)
            A = sp.Matrix([[1, sp.Rational(1, n), sp.Rational(1, n**2)] for n in n_])
            sol = A.solve(sp.Matrix([sp.nsimplify(v, rational=True) for v in v_]))
            two = (n_[-1] * v_[-1] - n_[-2] * v_[-2]) / (n_[-1] - n_[-2])  # S_inf + c/n only, last two
            s_inf = float(sol[0])
            print(f"  extrapolation (estimate) from n = {list(n_)}: S_inf = {s_inf:.5f} (c/n + d/n^2 model);"
                  f" {two:.5f} (c/n model, last two); c0^(7,1) = {float(known) + float(coef) * s_inf:.5f}")


if __name__ == "__main__":
    main()
