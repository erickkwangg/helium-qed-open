#!/usr/bin/env python3
"""RV4, second run: the fourth-order signal when the two beams are polarized at right angles.

LU16's reading does not give the polarizations; the precursor paper has both beams vertical (parallel).
The report says what would change if they were crossed: the upper level's peak would drop out and the
offset b would be larger.  This script checks that statement with the full master equation instead of
an argument.

Model.  J = 0 -> J = 1 with two linearly polarized beams at right angles: beam 1 drives |a> <-> |z>,
beam 2 drives |a> <-> |x> (two orthogonal upper states of the same level).  Everything else is as in
rv4_recheck_dm.py: momentum ladder n = -N..N with offset nu, kinetic energy delta (n + nu)^2,
  H = sum_n delta (n + nu)^2 (all three states) - D (Pz + Px)
      + g1 sum_n (|z n+1><a n| + h.c.) + g2 sum_n (|x n-1><a n| + h.c.)
  d rho/dt = -i [H, rho] - (1/2){G, rho} - gphi (Pa rho Pb + Pb rho Pa) - gzx (Pz rho Px + Px rho Pz)
             + beta gb sum_u w_u (Az_u rho Az_u^T + Ax_u rho Ax_u^T) + Lambda Pa
  G = Ga Pa + Gb (Pz + Px), Pb = Pz + Px; gzx = an extra decay of the coherence between the two upper
  states (collisions that disorient the level); Az_u = sum_n |a, n-u><z, n| and the same for x (each upper
  state returns to a on its own: for beams along y the interference term of a z and an x dipole
  integrates to zero for every direction cosine u, by the symmetry k_z -> -k_z).
  Signal: X(D) = [F(g, g) - F(g, 0) - F(0, g)] / g^4, F = total upper population, averaged over nu.

Expected, if only the lower level's hole and the returned atoms survive (N_a = Lambda/(2 delta Ga)):
  S_perp(D) = -(4 pi N_a / Gb) [ L(D - delta)/Ga - beta gb/(Ga Gb) sum_u w_u (L(D + u delta) + L(D - u delta))/2 ],
  centre of gravity b_perp = delta Gb/(Gb - beta gb).
For comparison the parallel case (rv4_recheck_dm.py) has the additional term L(D + delta)/Gb in the bracket.

All numbers are estimates (double precision).

Usage:  python reviews/RV4/rv4_recheck_crossed.py
Output: rv4_recheck_crossed_output.txt, rv4_recheck_crossed.json
"""
import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
W_U = {-1: 0.2, 0: 0.6, 1: 0.2}
lines = []


def out(s=""):
    lines.append(s)
    print(s, flush=True)


class VLadder:
    """Three states per momentum site: a (lower), z and x (upper).  Dense matrices, numpy only."""

    def __init__(self, N, Ga, Gb, gphi, beta_gb, gzx=0.0):
        self.N = N
        m = 2 * N + 1
        d = 3 * m
        self.m, self.d = m, d
        eye = np.eye(d)
        pa = np.diag(np.r_[np.ones(m), np.zeros(2 * m)])
        pz = np.diag(np.r_[np.zeros(m), np.ones(m), np.zeros(m)])
        px = np.diag(np.r_[np.zeros(2 * m), np.ones(m)])
        pb = pz + px
        loss = Ga * pa + Gb * pb
        relax = (-0.5 * (np.kron(loss, eye) + np.kron(eye, loss)) - gphi * (np.kron(pa, pb) + np.kron(pb, pa))
                 - gzx * (np.kron(pz, px) + np.kron(px, pz)))
        for u, w in W_U.items():
            for off in (m, 2 * m):                # |z, n> -> |a, n - u> and |x, n> -> |a, n - u>
                A = np.zeros((d, d))
                for i in range(m):
                    j = i - u
                    if 0 <= j < m:
                        A[j, off + i] = 1.0
                relax = relax + beta_gb * w * np.kron(A, A)
        self.relax = relax.astype(complex)
        self.eye = eye
        V1 = np.zeros((d, d)); V2 = np.zeros((d, d))
        for i in range(m - 1):                    # beam 1: |a n> -> |z n+1>
            V1[m + i + 1, i] = 1.0
        for i in range(1, m):                     # beam 2: |a n> -> |x n-1>
            V2[2 * m + i - 1, i] = 1.0
        self.V1 = V1 + V1.T
        self.V2 = V2 + V2.T
        self.src = pa.reshape(-1).astype(complex)
        self.trb = pb.reshape(-1)

    def upper_population(self, D, delta, nu, g1, g2):
        n = np.arange(-self.N, self.N + 1) + nu
        kin = delta * n ** 2
        H = np.diag(np.r_[kin, kin - D, kin - D]) + g1 * self.V1 + g2 * self.V2
        L = self.relax - 1j * (np.kron(H, self.eye) - np.kron(self.eye, H.T))
        rho = np.linalg.solve(L, -self.src)
        return float(np.real(self.trb @ rho))


def lor(z, gab):
    return gab / (gab ** 2 + z ** 2)


def formula(D, delta, Ga, Gb, gab, beta_gb, peak=0.0):
    """Hole and return (crossed polarizations); peak = 1 adds the upper level's term (parallel polarizations)."""
    ret = sum(w * 0.5 * (lor(D + u * delta, gab) + lor(D - u * delta, gab)) for u, w in W_U.items())
    na = 1.0 / (2 * delta * Ga)
    return -(4 * np.pi * na / Gb) * (lor(D - delta, gab) / Ga + peak * lor(D + delta, gab) / Gb - beta_gb / (Ga * Gb) * ret)


def cross_term(lad, D, delta, M, g):
    acc = 0.0
    for k in range(M):
        nu = k / M
        acc += (lad.upper_population(D, delta, nu, g, g) - lad.upper_population(D, delta, nu, g, 0.0)
                - lad.upper_population(D, delta, nu, 0.0, g)) / g ** 4
    return acc / M


def run_case(name, delta, Ga, Gb, gphi, beta_gb, N, M, Ds, g, gzx=0.0):
    gab = 0.5 * (Ga + Gb) + gphi
    lad = VLadder(N, Ga, Gb, gphi, beta_gb, gzx)
    out(f"{name}: delta = {delta}, Gamma_a = {Ga}, Gamma_b = {Gb}, gamma_ab = {gab:.4f}, beta gamma_b = {beta_gb}, "
        f"extra decay of the z-x coherence = {gzx}; ladder n = -{N}..{N} ({lad.d} states), {M} velocity offsets, g = {g}")
    peak = abs(formula(delta, delta, Ga, Gb, gab, beta_gb))          # size of the dip at D = +delta
    rows = []
    for D in Ds:
        val = cross_term(lad, D, delta, M, g)
        ref = formula(D, delta, Ga, Gb, gab, beta_gb)
        par = formula(D, delta, Ga, Gb, gab, beta_gb, peak=1.0)
        rows.append({"D": float(D), "master": val, "hole_and_return": ref, "parallel_form": par})
        out(f"   D = {D:+6.2f}: master equation {val:+.6f};  hole and return {ref:+.6f}  (difference {(val - ref) / peak:+.1e});"
            f"  with the upper level's peak {par:+.6f}  (difference {(val - par) / peak:+.1e})")
    X = np.array([r["master"] for r in rows]); R = np.array([r["hole_and_return"] for r in rows])
    P = np.array([r["parallel_form"] for r in rows])
    worst = float(np.max(np.abs(X - R)) / peak)
    worst_par = float(np.max(np.abs(X - P)) / peak)
    out(f"   largest difference, in units of the dip at D = +delta ({peak:.4f}): against hole and return {worst:.1e}; "
        f"against the parallel form {worst_par:.2f}")
    return {"rows": rows, "worst": worst, "worst_against_parallel_form": worst_par, "peak": peak,
            "params": {"delta": delta, "Ga": Ga, "Gb": Gb, "gphi": gphi, "beta_gb": beta_gb, "gzx": gzx, "N": N, "M": M, "g": g}}


def main():
    res = {}
    out("RV4 second run: beams polarized at right angles, full master equation on a momentum ladder (estimates)")
    out("=" * 110)
    out("X(D) = [F(g,g) - F(g,0) - F(0,g)]/g^4, F = total upper-level population (both upper states)")
    out("")
    out("1. Resolved doublet, generic rates, with return of atoms and extra dephasing (the rates of rv4_recheck_dm.py case 1)")
    res["resolved"] = run_case("   case 1", delta=1.5, Ga=0.6, Gb=1.1, gphi=0.15, beta_gb=0.5, N=7, M=16,
                               Ds=np.linspace(-4.5, 4.5, 7), g=0.004)
    out("")
    out("2. The same with a fast extra decay of the coherence between the two upper states (three points)")
    res["with_zx_decay"] = run_case("   case 2", delta=1.5, Ga=0.6, Gb=1.1, gphi=0.15, beta_gb=0.5, N=7, M=16,
                                    Ds=np.array([-1.5, 0.0, 1.5]), g=0.004, gzx=2.0)
    out("")
    out("3. In words")
    ok = res["resolved"]["worst"] < 5e-4 and res["with_zx_decay"]["worst"] < 5e-4
    out("   With crossed polarizations the signal is the lower level's hole at +delta and the returned atoms; the upper")
    out(f"   level's peak at -delta is absent (largest difference from that form {max(res['resolved']['worst'], res['with_zx_decay']['worst']):.1e} of the dip; the parallel")
    out(f"   form is off by {res['resolved']['worst_against_parallel_form']:.2f} of it).  The coherence between the two upper states, which both beams")
    out("   create together, leaves nothing after the velocity average, whatever its decay rate.")
    out("   Centre of gravity: b_perp = delta Gb/(Gb - beta gb).  Helium's radiative rates: "
        f"{1.7479 / (1.7479 - 0.9711):.3f} delta, against 1.454 delta for parallel beams.")
    out("   Under LU16's procedure with collisions (rv4_lu16.py, central loss model): about 288 kHz against 164 kHz.")
    res["agrees_with_hole_and_return"] = bool(ok)
    res["b_perp_over_delta_radiative"] = 1.7479 / (1.7479 - 0.9711)
    (HERE / "rv4_recheck_crossed.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_recheck_crossed_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
