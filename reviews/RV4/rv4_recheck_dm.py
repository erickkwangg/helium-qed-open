#!/usr/bin/env python3
"""RV4, second run: the fourth-order signal from the full master equation, by a third code path.

The first run derived the intermodulated signal twice: by computer algebra (rv4_perturbative.py) and
with an element-wise numerical solver (rv4_gobe.py).  The second run's rv4_recheck.py uses rate
equations, which assume where each resonance sits.  This script assumes nothing of that kind: it
builds the (dense) Liouvillian of the *whole* density matrix of a two-level atom on a ladder of momentum
states (every coherence between every pair of states kept), solves for the steady state, and
extracts the part of the total upper-level population that needs both beams.  The positions of the
resonances then come out of the kinetic energies alone.

Model (the same physical model as the first run, written independently)
  states |a, n> and |b, n>, n = -N..N, momentum (n + nu) hbar k; kinetic energy delta (n + nu)^2
  H = sum_n delta (n + nu)^2 (|a n><a n| + |b n><b n|) - D sum_n |b n><b n|
      + g1 sum_n (|b n+1><a n| + h.c.) + g2 sum_n (|b n-1><a n| + h.c.)          (rotating frame)
  d rho/dt = -i [H, rho] - (1/2){G, rho} - gphi (Pa rho Pb + Pb rho Pa)
             + beta gb sum_u w_u A_u rho A_u^T + Lambda Pa
  G = Ga Pa + Gb Pb (loss from each level), gphi = extra dephasing of the optical coherence
  (gamma_ab = (Ga + Gb)/2 + gphi), A_u = sum_n |a, n-u><b, n| (the decay that returns the atom, the
  photon leaving with direction cosine u; three-point rule u = -1, 0, +1 with weights 1/5, 3/5, 1/5,
  which has the <u^2> = 2/5 of the pi decay seen along the beams), Lambda = the discharge's feeding of a.
  Signal: X(D) = [F(g, g) - F(g, 0) - F(0, g)] / g^4, F = total population of b, averaged over the
  offset nu (the continuous velocity distribution).

Compared with the first run's closed form (rv4_perturbative_output.txt, section 1), N_a = Lambda/(2 delta Ga):
  S3(D) = -(4 pi N_a / Gb) [ L(D - delta)/Ga + L(D + delta)/Gb
                             - beta gb/(Ga Gb) sum_u w_u (L(D + u delta) + L(D - u delta))/2 ],
  L(z) = gamma_ab/(gamma_ab^2 + z^2).

All numbers are estimates (double precision).  The fields are weak (g = 0.004 gamma_ab), so the next
order in g^2 is below 1e-4 of the signal; the velocity average must be fine (section 0 of the output).

Usage:  python reviews/RV4/rv4_recheck_dm.py
Output: rv4_recheck_dm_output.txt, rv4_recheck_dm.json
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


class Ladder:
    """Operators that do not depend on the detuning, the fields or the offset (dense matrices, numpy only)."""

    def __init__(self, N, Ga, Gb, gphi, beta_gb):
        self.N = N
        m = 2 * N + 1
        d = 2 * m
        self.m, self.d = m, d
        eye = np.eye(d)
        pa = np.diag(np.r_[np.ones(m), np.zeros(m)])
        pb = np.diag(np.r_[np.zeros(m), np.ones(m)])
        loss = Ga * pa + Gb * pb
        relax = -0.5 * (np.kron(loss, eye) + np.kron(eye, loss)) - gphi * (np.kron(pa, pb) + np.kron(pb, pa))
        for u, w in W_U.items():
            A = np.zeros((d, d))
            for i in range(m):                    # |b, n> -> |a, n - u>
                j = i - u
                if 0 <= j < m:
                    A[j, m + i] = 1.0
            relax = relax + beta_gb * w * np.kron(A, A)
        self.relax = relax.astype(complex)
        self.eye = eye
        # couplings: beam 1 takes |a n> to |b n+1>, beam 2 to |b n-1>
        V1 = np.zeros((d, d)); V2 = np.zeros((d, d))
        for i in range(m - 1):
            V1[m + i + 1, i] = 1.0
        for i in range(1, m):
            V2[m + i - 1, i] = 1.0
        self.V1 = V1 + V1.T
        self.V2 = V2 + V2.T
        self.src = pa.reshape(-1).astype(complex)      # Lambda = 1
        self.trb = pb.reshape(-1)

    def upper_population(self, D, delta, nu, g1, g2):
        n = np.arange(-self.N, self.N + 1) + nu
        kin = delta * n ** 2
        H = np.diag(np.r_[kin, kin - D]) + g1 * self.V1 + g2 * self.V2
        L = self.relax - 1j * (np.kron(H, self.eye) - np.kron(self.eye, H.T))
        rho = np.linalg.solve(L, -self.src)
        return float(np.real(self.trb @ rho))


def formula(D, delta, Ga, Gb, gab, beta_gb):
    def lor(z):
        return gab / (gab ** 2 + z ** 2)
    ret = sum(w * 0.5 * (lor(D + u * delta) + lor(D - u * delta)) for u, w in W_U.items())
    na = 1.0 / (2 * delta * Ga)
    return -(4 * np.pi * na / Gb) * (lor(D - delta) / Ga + lor(D + delta) / Gb - beta_gb / (Ga * Gb) * ret)


def cross_term(lad, D, delta, M, g):
    """X(D): the part of the upper-level population that needs both beams, per g^4, averaged over M offsets."""
    acc = 0.0
    for k in range(M):
        nu = k / M
        acc += (lad.upper_population(D, delta, nu, g, g) - lad.upper_population(D, delta, nu, g, 0.0)
                - lad.upper_population(D, delta, nu, 0.0, g)) / g ** 4
    return acc / M


def run_case(name, delta, Ga, Gb, gphi, beta_gb, N, M, Ds, g):
    gab = 0.5 * (Ga + Gb) + gphi
    lad = Ladder(N, Ga, Gb, gphi, beta_gb)
    out(f"{name}: delta = {delta}, Gamma_a = {Ga}, Gamma_b = {Gb}, gamma_ab = {gab:.4f}, beta gamma_b = {beta_gb}; "
        f"ladder n = -{N}..{N} ({lad.d} states, {lad.d ** 2} density-matrix elements), {M} velocity offsets, g = {g}")
    rows = []
    for D in Ds:
        val = cross_term(lad, D, delta, M, g)
        ref = formula(D, delta, Ga, Gb, gab, beta_gb)
        rows.append({"D": float(D), "master": val, "formula": ref})
        out(f"   D = {D:+6.2f}: master equation {val:+.6f};  closed form {ref:+.6f};  ratio - 1 = {val / ref - 1:+.1e}")
    X = np.array([r["master"] for r in rows]); R = np.array([r["formula"] for r in rows])
    Dg = np.array([r["D"] for r in rows])
    cog = float(np.sum(Dg * X) / np.sum(X)); cog_ref = float(np.sum(Dg * R) / np.sum(R))
    worst = float(np.max(np.abs(X / R - 1)))
    out(f"   largest |ratio - 1| = {worst:.1e};  centre of gravity on these points: master equation {cog / delta:+.4f} delta, "
        f"closed form {cog_ref / delta:+.4f} delta")
    return {"rows": rows, "worst": worst, "cog_over_delta": cog / delta, "cog_formula_over_delta": cog_ref / delta,
            "params": {"delta": delta, "Ga": Ga, "Gb": Gb, "gphi": gphi, "beta_gb": beta_gb, "N": N, "M": M, "g": g}}


def main():
    res = {}
    out("RV4 second run: the fourth-order signal from the full master equation on a momentum ladder (estimates)")
    out("=" * 110)
    out("X(D) = [F(g,g) - F(g,0) - F(0,g)]/g^4, F = total upper-level population; closed form = the first run's three Lorentzians")
    out("")
    out("0. How fine the velocity average must be (case 1's rates, no return, D = -delta, g = 0.004)")
    delta, Ga, Gb, gphi = 1.5, 0.6, 1.1, 0.15
    lad = Ladder(11, Ga, Gb, gphi, 0.0)
    ref = formula(-delta, delta, Ga, Gb, 0.5 * (Ga + Gb) + gphi, 0.0)
    conv = {}
    for M in (3, 6, 12, 24):
        val = cross_term(lad, -delta, delta, M, 0.004)
        conv[str(M)] = val / ref - 1
        out(f"   {M:2d} offsets (velocity step {2 * delta / M:.3f} gamma_ab): master equation / closed form - 1 = {val / ref - 1:+.1e}")
    out("   The sum over discrete velocities converges only when the step is small against Gamma_a/2, the decay rate of the")
    out("   momentum coherence rho(a n, a n+2) of the long-lived level as a function of the Doppler shift (error about")
    out("   exp(-pi Gamma_a / step)).  With too coarse a step that coherence, whose contribution vanishes in the true velocity")
    out("   integral, leaves a spurious term at D = -delta.  The cases below use steps of 0.15 and less.  What is left at")
    out("   24 offsets is the next order in g^2.")
    res["convergence_in_offsets"] = conv
    out("")
    out("1. Resolved doublet (recoil larger than the width), generic rates, with return of atoms and extra dephasing")
    res["resolved"] = run_case("   case 1", delta=1.5, Ga=0.6, Gb=1.1, gphi=0.15, beta_gb=0.5, N=11, M=20,
                               Ds=np.linspace(-4.0, 4.0, 9), g=0.004)
    out("   The stronger component sits at D = +delta and belongs to the longer-lived level a (lower): the sign of b.")
    out("")
    out("2. Helium's rates in units of its natural half-width (Gamma_a = 0.2521, Gamma_b = 1.7479, beta gamma_b = 0.9711,")
    out("   gamma_ab = 1, no collisions), recoil 1.2 times the half-width (54 times helium's)")
    res["helium_ratios"] = run_case("   case 2", delta=1.2, Ga=0.2521, Gb=1.7479, gphi=0.0, beta_gb=0.9711, N=12, M=28,
                                    Ds=np.linspace(-3.6, 3.6, 7), g=0.004)
    out("   first moment of the closed form over all D: (Gb - Ga)/(Ga + Gb - beta gb) = "
        f"{(1.7479 - 0.2521) / (2.0 - 0.9711):+.4f} delta (the sums above cover |D| <= 3.6 only)")
    out("")
    out("3. Limit: no return, equal lifetimes (symmetric doublet)")
    r = run_case("   case 3", delta=1.5, Ga=0.8, Gb=0.8, gphi=0.2, beta_gb=0.0, N=11, M=16, Ds=np.linspace(-3.0, 3.0, 5), g=0.004)
    res["symmetric"] = r
    asym = max(abs(a["master"] - b["master"]) for a, b in zip(r["rows"], r["rows"][::-1])) / max(abs(a["master"]) for a in r["rows"])
    out(f"   symmetric doublet: X(D) - X(-D) is at most {asym:.1e} of the largest value; centre of gravity {r['cog_over_delta']:+.5f} delta")
    res["symmetric_asymmetry"] = asym
    (HERE / "rv4_recheck_dm.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_recheck_dm_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
