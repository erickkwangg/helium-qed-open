"""W3c (blind checker), run 35: the ³S channel of 2³P at its pole: the source <2³S|grad|2³P> in two forms, and R3c's
po.py conventions against the shared pstate.py basis. Orientation for the 2³P rules (NOTES.md section 48); no QED
number, no rule.

The 2³S pole's residue in P(k) is c^2 = |<2³S|P|2³P>|^2 (one Cartesian component; normalized states). The rows of the
2³P rules will take the ³S channel's source <chi_j|P|Psi> from R3c's po.b_vector, which computes the reverse element
<F_k|(grad1 + grad2) psi_S>, summed over the three components, divided by pi^2, for po.py's ³P-odd functions
F_k = x1 phi_k - x2 phi_k(2, 1). Two things are checked here before any row uses it:

  (1) po.py's F_k are the shared pstate.py functions Phi_m = r1_m phi - r2_m phi~ (task H3), up to the stated factors:
      po.py sums over the three components and drops pi^2, pstate.py takes one component and drops 2 pi^2, so
      S_po = 6 S_pstate and H_po = 6 H_pstate exactly (checked on the exact rational matrices at small omega).
  (2) For eigenstates, grad = -i P and P = i[H, R] (R = r1 + r2) give <Psi_P|grad|psi_S> = -k0 <Psi_P|R|psi_S>,
      k0 = E(2³P) - E(2³S). The velocity element V comes from po.b_vector; the length element L from the overlap identity
      of po.py's docstring, <F_k|(x1 + x2) psi_S> = 2 Int phi_k (r1^2 + d) psi_S (d = r1 . r2; (x1 + x2) psi_S is odd under
      exchange, like F_k). V + k0 L -> 0 as both states converge tests the source, the sign conventions and the states.

Normalized (one component): |<psi_S|d/dz_tot|Psi_z>|^2 = V^2 / (36 s_S s_P), |<psi_S|Z_tot|Psi_z>|^2 = L^2/(36 s_S s_P),
with s = x^T S x of each state (the solvers drop 2 pi^2 from the norms; V and L drop pi^2 and sum three components).
Also printed, as an internal check of the two forms only: the absorption oscillator strength in the length form,
f_L = 2 k0 |<Z_tot>|^2, and in the velocity form, f_V = (2/k0) |<d/dz_tot>|^2 (sum over the three final M of
(2/3) k0 |<R>|^2, and the same with P/k0). No published value is compared here.

Run:  python helium/checks/w3c/he_2p_s_residue.py [omega ...]      (default 2 for the convention check, 4 to 7)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
import sympy as sp  # noqa: E402
from pe import lin, mono, mul  # noqa: E402
import po  # noqa: E402
from pstate import build_components_p, pstate_set  # noqa: E402
from states import STATE_SETUPS, solve_state  # noqa: E402

R1SQ_PLUS_D = lin((1, po.R1SQ), (1, po.DOT))  # r1^2 + r1 . r2


def length_vector(basis, psi_prims, psi_x, s_psi=-1):
    """l_k / pi^2 = <F_k|(x1 + x2) psi> / pi^2 summed over the components, = 2 sum_m x_m Int phi_k (r1^2 + d)(chi_m + s chi~_m)."""
    max_power = max(max(f.a + f.b + f.c for f in basis), max(g.a + g.b + g.c for g in psi_prims)) + 2
    el = po.Elements(max_power)
    out = []
    for f in basis:
        tot = 0
        for xm, g in zip(psi_x, psi_prims):
            gt = g.swapped()
            tot += xm * (el.integral(f, mul(R1SQ_PLUS_D, mono(g.a, g.b, g.c)), g)
                         + s_psi * el.integral(f, mul(R1SQ_PLUS_D, mono(gt.a, gt.b, gt.c)), gt))
        out.append(2 * tot)
    return out


def p_basis(omega):
    basis = []
    for al, be in STATE_SETUPS["2^3P"]["sets"]:
        basis += pstate_set(omega, al, be)
    return basis


def convention_check(omega=2):
    """S_po - 6 S_pstate and H_po - 6 H_pstate, exactly, on the 2³P basis at a small omega."""
    basis = p_basis(omega)
    Hpo, Spo = po.build_matrices(basis, 2, sign=-1, lam=1)
    S, T, V, W = build_components_p(basis)
    H = T - 2 * V + W
    n = len(basis)
    ds = max(abs(Spo[i, j] - 6 * S[i, j]) for i in range(n) for j in range(n))
    dh = max(abs(Hpo[i, j] - 6 * H[i, j]) for i in range(n) for j in range(n))
    return n, ds, dh


def residue(omega, prec=256):
    st_s = solve_state("2^3S", omega, prec=prec)
    st_p = solve_state("2^3P", omega, prec=prec)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        b = po.b_vector(st_p.basis, st_s.basis, st_s.x, s_psi=-1)
        lv = length_vector(st_p.basis, st_s.basis, st_s.x, s_psi=-1)
        V = sum((x * v for x, v in zip(st_p.x, b)), flint.arb(0))
        L = sum((x * v for x, v in zip(st_p.x, lv)), flint.arb(0))
        k0 = st_p.energy - st_s.energy
        norm = 36 * st_s.s * st_p.s
        out = dict(omega=omega, nS=len(st_s.basis), nP=len(st_p.basis), k0=k0, V=V, L=L, rel=(V + k0 * L) / V,
                   c2=V * V / norm, z2=L * L / norm)
        out["fV"] = 2 * out["c2"] / k0
        out["fL"] = 2 * k0 * out["z2"]
    finally:
        flint.ctx.prec = old
    return out


def ypp18_l0_weight():
    """YPP18 (arXiv:1808.00806v3 source, subsection "Angular decomposition", lines 410 to 460): the reference vector
    state is normalized as sum_i <phi^i|phi^i> = 1, and P_{L=0}(k) = (1/3) <Psi_0|(E - H - k)^-1_{³S}|Psi_0> with
    Psi_0 = P . phi. Its 2³S residue (1/3)|<psi_S|Psi_0>|^2 against the per-component |<psi_S|P_z|Psi_z>|^2
    (<Psi_z|Psi_z> = 1) and this script's V^2/(36 s_S s_P). Inputs: sum_i <psi_S|grad^i Psi_i> = -pi^2 V (po.py's V sums
    the three components and drops pi^2; real functions, grad anti-Hermitian), the per-component element is a third of
    it (rotational invariance), and the solvers' norms are 2 pi^2 s. Returns the two differences (both must be 0)."""
    V, sS, sP = sp.symbols("V s_S s_P", positive=True)
    pi2 = sp.pi ** 2
    ypp = sp.Rational(1, 3) * (pi2 * V) ** 2 / ((2 * pi2 * sS) * (3 * 2 * pi2 * sP))
    per_component = (pi2 * V / 3) ** 2 / ((2 * pi2 * sS) * (2 * pi2 * sP))
    mine = V ** 2 / (36 * sS * sP)
    return sp.simplify(ypp - mine), sp.simplify(per_component - mine)


def main(omegas=(4, 5, 6, 7)):
    d1, d2 = ypp18_l0_weight()
    print(f"(0) YPP18's (1/3)|<2³S|Psi_0>|^2 minus V^2/(36 s_S s_P): {d1}; per component minus it: {d2}")
    t = time.time()
    n, ds, dh = convention_check(2)
    print(f"(1) po.py against pstate.py on the 2³P basis at omega 2 ({n} functions): max |S_po - 6 S| = {ds}, "
          f"max |H_po - 6 H| = {dh}  ({time.time() - t:.1f} s)", flush=True)
    rows = []
    for om in omegas:
        t = time.time()
        r = residue(om)
        rows.append(r)
        print(f"(2) omega {om} (N_S {r['nS']}, N_P {r['nP']}): k0 = {r['k0'].str(12)}  V = {r['V'].str(15)}  "
              f"L = {r['L'].str(15)}  (V + k0 L)/V = {r['rel'].str(3)}", flush=True)
        print(f"    c^2 = |<2³S|P_z|2³P_z>|^2 = {r['c2'].str(12)}  |<Z>|^2 = {r['z2'].str(12)}  "
              f"f_V = {r['fV'].str(10)}  f_L = {r['fL'].str(10)}  f_V - f_L = {(r['fV'] - r['fL']).str(3)}"
              f"  ({time.time() - t:.1f} s)", flush=True)
    for r1, r2 in zip(rows[:-1], rows[1:]):
        print(f"steps omega {r1['omega']} -> {r2['omega']}: c^2 {(r2['c2'] - r1['c2']).str(3)}, "
              f"f_L {(r2['fL'] - r1['fL']).str(3)}, f_V {(r2['fV'] - r1['fV']).str(3)}")
    return (n, ds, dh), rows


if __name__ == "__main__":
    args = [int(a) for a in sys.argv[1:]]
    main(tuple(args) if args else (4, 5, 6, 7))
