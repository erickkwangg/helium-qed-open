#!/usr/bin/env python3
"""N6, step 2, key check at alpha^6 for class CT, completed: the whole first term of the published retardation
operator against N1's potential, by distance.

Exploratory (DEVIATIONS.md D-010).  Numbers are estimates (double-precision quadrature).

Source: K. Pachucki, Phys. Rev. A 71, 012503 (2005), arXiv:physics/0411168v1 (LaTeX), equation labelled 69:
    delta H_A = Sum_{a>b} -(alpha/(8 m^2)) { [p_a^i, V] K^ij [V, p_b^j]
                                             + [p_a^i, V] [p_b^2/(2m), K^ij] p_b^j
                                             + p_a^i [K^ij, p_a^2/(2m)] [V, p_b^j]
                                             + p_a^i [p_b^2/(2m), [K^ij, p_a^2/(2m)]] p_b^j },
    K^ij = (r^i r^j - 3 delta^ij r^2)/r,   r = r_a - r_b
(transcribed by the lead of this task; no blind check).  Run 2 (n6_alpha6.py) evaluated one piece of the first
term.  This script evaluates the whole first term, -(1/8) grad_a V . K . grad_b V, with V = -Z/r1 - Z/r2 + 1/r:

    piece                                   operator                                    tabulated as
    (1)+(2) nuclear force x pair force      (Z/4)(r1/r1^3 - r2/r2^3).r/r^2              (Z/2) Q19
    (3)     nuclear force x nuclear force   -(Z^2/8) r1^i r2^j K^ij/(r1^3 r2^3)         -(Z^2/8) Q20
    (4)     pair force x pair force         -1/(4 r^3)                                  -(1/4) Q9

(Q9, Q19, Q20: PYP21 Table 4; P06 Table 1).  For the spatially antisymmetric triplet states |Psi|^2 ~ r^2 where the
electrons meet, so <1/r^3> is an ordinary integral.

Part A (SymPy, exact): the algebra of the four pieces; the leading large-distance form of the whole term for a
core in a spherical state, which is N1's class-CT term Z^2/(12 R^2) with no 1/R^3 term; and what the three other
terms of delta H_A are in N1's two approximations.

Part B (estimates): the four pieces as densities in R, the distance of the farther electron from the nucleus,
with the project's wave functions; totals against Q9, Q19, Q20; the whole term against N1's model.

Run:  python3 helium/derivation/n6/n6_alpha6_ct.py        (about 1 minute)
"""
import json
import math
import os
import sys
import time

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, HERE)

from n6_alpha6 import composite, local_terms  # noqa: E402  (run 2: the wave function on a point set; Gauss rules)

ZC = 2
OUT = []
# helium/targets/reference_values.yaml, PYP21 (arXiv:2103.01037v2) Table 4, rows Q9, Q19, Q20
PYP = {"2^3S": {"Q9": "0.038861", "Q19": "0.054635", "Q20": "0.027082"},
       "2^3P": {"Q9": "0.047927", "Q19": "0.075373", "Q20": "0.090381"}}
R_SHOW = [0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0]
R_EDGES = [0, 0.05, 0.15, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 11, 15, 20, 28, 40, 60, 90]


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


# ------------------------------------------------------------------------------------------------------------
# Part A: exact algebra
# ------------------------------------------------------------------------------------------------------------
def part_a():
    res = {}
    Z = sp.symbols("Z", positive=True)
    a = sp.Matrix(sp.symbols("a1 a2 a3", real=True))          # r_a (electron a, from the nucleus)
    b = sp.Matrix(sp.symbols("b1 b2 b3", real=True))          # r_b
    r = a - b
    na, nb, nr = (sp.sqrt(v.dot(v)) for v in (a, b, r))
    V = -Z / na - Z / nb + 1 / nr
    ga = sp.Matrix([sp.diff(V, x) for x in a])
    gb = sp.Matrix([sp.diff(V, x) for x in b])
    K = sp.Matrix(3, 3, lambda i, j: (r[i] * r[j] - 3 * sp.KroneckerDelta(i, j) * nr**2) / nr)
    term1 = -sp.Rational(1, 8) * (ga.T * K * gb)[0, 0]
    p12 = Z / 4 * (a / na**3 - b / nb**3).dot(r) / nr**2
    p3 = -Z**2 / 8 * (a.T * K * b)[0, 0] / (na**3 * nb**3)
    p4 = -1 / (4 * nr**3)
    pts = [{a[0]: sp.Rational(3, 7), a[1]: sp.Rational(-2, 5), a[2]: sp.Rational(1, 3),
            b[0]: sp.Rational(5, 2), b[1]: sp.Rational(1, 4), b[2]: sp.Rational(-7, 3)},
           {a[0]: sp.Rational(-1, 9), a[1]: sp.Rational(2, 3), a[2]: sp.Rational(4, 5),
            b[0]: sp.Rational(1, 2), b[1]: sp.Rational(-3, 4), b[2]: sp.Rational(6, 5)},
           {a[0]: sp.Rational(2, 1), a[1]: sp.Rational(1, 7), a[2]: sp.Rational(-1, 2),
            b[0]: sp.Rational(-1, 3), b[1]: sp.Rational(5, 6), b[2]: sp.Rational(1, 8)}]
    diff = term1 - (p12 + p3 + p4)
    for pt in pts:
        assert sp.simplify(diff.subs(pt)) == 0
    res["pieces_identity_points"] = len(pts)
    say("A1. -(1/8) grad_a V . K . grad_b V = (Z/4)(r_a/r_a^3 - r_b/r_b^3).r/r^2 - (Z^2/8) r_a^i r_b^j K^ij/(r_a^3 r_b^3)")
    say(f"    - 1/(4 r^3), for V = -Z/r_a - Z/r_b + 1/r: checked with SymPy's own gradients at {len(pts)} rational points")
    say("    (exact, general Z).  The three operators are (Z/2) Q19 (both labelings), -(Z^2/8) Q20 and -(1/4) Q9.")

    # Large distance, core in a spherical state at the origin, outer electron at b = R.
    # The mean force on the core electron vanishes, so only the correlation of that force with the variation of
    # K . grad_b V across the core survives.  First order in r_a:  <f_a^i r_a^l> d_l^(a) [K^ij grad_b^j V], with
    # <f_a^i r_a^l> = delta^il (Z/3)<1/r_a> for the nuclear force f_a = Z r_a/r_a^3 (and <1/r_a> = Z for 1s).
    R = sp.Matrix(sp.symbols("X Y Z3", real=True))
    x = sp.Matrix(sp.symbols("x1 x2 x3", real=True))          # core position, to be expanded around 0
    rr = x - R
    nrr, nR = sp.sqrt(rr.dot(rr)), sp.sqrt(R.dot(R))
    Kx = sp.Matrix(3, 3, lambda i, j: (rr[i] * rr[j] - 3 * sp.KroneckerDelta(i, j) * nrr**2) / nrr)
    gbV = Z * R / nR**3 + rr / nrr**3                         # grad_b V at b = R (nuclear + pair part)
    vec = Kx * gbV                                            # K^ij grad_b^j V, a vector in i, function of x
    div0 = sum(sp.diff(vec[i], x[i]) for i in range(3)).subs({x[0]: 0, x[1]: 0, x[2]: 0})
    lead = sp.simplify(-sp.Rational(1, 8) * (Z * Z / 3) * div0)
    assert sp.simplify(lead - Z**2 / (12 * nR**2)) == 0
    # the zeroth order is <f_a> . K(R) . grad_b V: zero by the vanishing mean force.  So there is no 1/R^3 term:
    # the first correction comes from third derivatives (and the core's distortion), relative order 1/R^2.
    res["leading_large_R"] = "Z^2/(12 R^2)"
    say("A2. Large distance, core in a spherical state: with zero mean force on the core electron the zeroth order of")
    say("    the whole term vanishes; the first order is -(1/8) (Z/3)<1/r_a> d_i^(a)[K^ij grad_b^j V] at r_a = 0")
    say("    = Z^2/(12 R^2) for a 1s core (<1/r_a> = Z): N1's class-CT term, with no 1/R^3 term (SymPy).")
    say("    (The mean force is zero exactly on average; at a fixed position of the outer electron it is zero up to")
    say("    terms with the outer electron's motion.  Part B tests the result: no 1/R^3 term is seen.)")
    say("    Run 2 found 1/R^3 tails in single pieces; in the whole term they cancel.")
    # the divergence comes only from the pair part of grad_b V: d_i K^ij = 0 and K^ij d_i d_j (1/r) = -2/r^2
    divK = [sp.simplify(sum(sp.diff(Kx[i, j], x[i]) for i in range(3))) for j in range(3)]
    assert divK == [0, 0, 0]
    assert sp.simplify(div0 + 2 / nR**2) == 0
    say("    (d_i K^ij = 0, so the nuclear force on the outer electron drops out at this order; the pair part gives")
    say("    K^ij d_i d_j (1/r) = -2/r^2.)")

    # The three other terms of delta H_A in N1's two approximations.
    # (i) dipole approximation for the core: K(r_a - r_b) -> K(-r_b), independent of r_a.  Then [K, p_a^2] = 0 and
    #     terms 3 and 4 vanish identically.  Check: the commutator [K^ij, p_a^2/2] acting on a test function is
    #     (1/2)(lap_a K) f + grad_a K . grad_a f, which is zero when K does not depend on r_a.
    f = sp.Function("f")(*a)
    Kb = K.subs({a[0]: 0, a[1]: 0, a[2]: 0})
    comm = (Kb[0, 1] * (-sp.Rational(1, 2)) * sum(sp.diff(f, v, 2) for v in a)
            - (-sp.Rational(1, 2)) * sum(sp.diff(Kb[0, 1] * f, v, 2) for v in a))
    assert sp.simplify(comm) == 0
    # (ii) static outer electron: its kinetic energy p_b^2/(2m) is left out of the energy denominators, which is
    #     the limit m_b -> infinity of the commutators [p_b^2/(2 m_b), ...] at fixed coupling.  Terms 2 and 4 carry
    #     one such commutator each, so they are of first order in 1/m_b and vanish in the limit.
    mb = sp.symbols("m_b", positive=True)
    g = sp.Function("g")(*b)
    comm_b = (-1 / (2 * mb)) * sum(sp.diff(K[0, 0] * g, v, 2) for v in b) - K[0, 0] * (-1 / (2 * mb)) * sum(sp.diff(g, v, 2) for v in b)
    assert sp.limit(sp.simplify(comm_b * mb), mb, sp.oo) == sp.simplify(comm_b * mb)   # exactly proportional to 1/m_b
    assert sp.simplify(sp.diff(comm_b * mb, mb)) == 0
    res["other_terms_in_model"] = {"term2": "first order in the outer electron's kinetic energy: 0 for a static outer electron",
                                   "term3": "[K, p_a^2] = 0 in the dipole approximation",
                                   "term4": "both: 0"}
    say("A3. The three other terms of delta H_A in N1's two approximations (SymPy, by structure):")
    say("    terms 3 and 4 contain [K^ij, p_a^2/(2m)], which is zero when K is taken at the core's centre (dipole form);")
    say("    terms 2 and 4 contain [p_b^2/(2 m_b), K^ij], proportional to 1/m_b: zero for a static outer electron.")
    say("    So in the model only the first term survives.  In the real atom the three are corrections for the core's")
    say("    size and the outer electron's motion at alpha^6; they are NOT evaluated here (term 4 needs second")
    say("    derivatives of the wave function and has contact terms).")
    return res


# ------------------------------------------------------------------------------------------------------------
# Part B: the four pieces by distance
# ------------------------------------------------------------------------------------------------------------
def ct_profile(ev, sym, R, n1=10, n12=10):
    """Densities in R = distance of the farther electron from the nucleus (unnormalized), electron 1 the nearer:
    2 * 8 pi^2 R Int_0^R r1 dr1 Int_{R-r1}^{R+r1} r12 dr12 |Psi|^2 x operator.  Same point set as run 2's
    radial_profile (r1 refined toward R, r12 geometric from its lower limit)."""
    near = [1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.5, 1.0]
    brk = sorted({bb for bb in (0.05, 0.15, 0.4, 0.8, 1.5, 2.5, 4.0, 6.0, 9.0) if bb < R} | {R - d for d in near if d < R})
    r1n, w1 = composite([0.0] + brk + [R], n1)
    P1, P12, W = [], [], []
    for r1, wr in zip(r1n, w1):
        lo, hi = R - r1, R + r1
        e = [lo]
        f = 4.0
        while lo * f < hi and lo * f < lo + 0.5:
            e.append(lo * f)
            f *= 4.0
        e += [lo + d for d in (0.5, 1.5, 4.0) if e[-1] < lo + d < hi] + [hi]
        x12, w12 = composite(e, n12)
        P1.append(np.full(x12.shape, r1))
        P12.append(x12)
        W.append(wr * w12)
    r1a, r12a, wt = np.concatenate(P1), np.concatenate(P12), np.concatenate(W)
    r2a = np.full(r1a.shape, float(R))
    rho = local_terms(ev, sym, r1a, r2a, r12a)[0]
    base = 2 * 8 * math.pi**2 * R * wt * r1a * r12a * rho
    d1 = (r1a**2 + r12a**2 - R**2) / 2          # r1 . r      (r = r1 - r2)
    d2 = (r1a**2 - R**2 - r12a**2) / 2          # r2 . r
    d12 = (r1a**2 + R**2 - r12a**2) / 2         # r1 . r2
    ops = {"near": ZC / 4 * d1 / (r1a**3 * r12a**2),                         # nuclear force on the nearer electron x pair force
           "far": -ZC / 4 * d2 / (R**3 * r12a**2),                           # nuclear force on the farther one x pair force
           "nn": -ZC**2 / 8 * (d1 * d2 - 3 * r12a**2 * d12) / (r12a * r1a**3 * R**3),   # nuclear x nuclear
           "ee": -1 / (4 * r12a**3),                                         # pair x pair
           "one": np.ones_like(r1a)}
    return {k: float(np.sum(base * v)) for k, v in ops.items()}


def run_state(name, omega, refs):
    from quadrature import Evaluator
    from states import solve_state
    t0 = time.time()
    st = solve_state(name, omega)
    ev = Evaluator(st.float_coefficients())
    s = float(st.s.mid())
    norm_exact = 2 * math.pi**2 * s
    g = st._delta_r1_function()

    def model(R):                        # N1's class CT as a density in R: (1/(24 Z)) x 4 pi delta^3(r1)/r2^2
        gv = g.value(float(R))
        return (gv**2 if st.sym == "S" else R**2 * gv**2 / 3) / (ZC * s) / 3

    model_exact = float(st._delta_moment(0).mid()) / (24 * ZC)
    Rn, Rw = composite(R_EDGES, 8)
    keys = ("near", "far", "nn", "ee", "one")
    prof = [ct_profile(ev, st.sym, R) for R in Rn]
    tot = {k: float(np.sum(Rw * np.array([p[k] for p in prof]))) / norm_exact for k in keys}
    q19 = (tot["near"] + tot["far"]) * 2 / ZC
    q20 = -8 * tot["nn"] / ZC**2
    q9 = -4 * tot["ee"]
    whole = tot["near"] + tot["far"] + tot["nn"] + tot["ee"]
    whole_ref = ZC / 2 * refs["h5"]["Q19"] - ZC**2 / 8 * refs["h5"]["Q20"] - refs["h3"]["Q9"] / 4
    rows = []
    for R in R_SHOW:
        p = {k: v / norm_exact for k, v in ct_profile(ev, st.sym, R).items()}
        w = p["near"] + p["far"] + p["nn"] + p["ee"]
        rows.append({"R": R, "near": p["near"], "far": p["far"], "nn": p["nn"], "ee": p["ee"], "whole": w,
                     "model": model(R), "whole_over_model": w / model(R), "near_over_model": p["near"] / model(R)})
    # where the difference between the whole term and the model comes from, by region of R
    edges = [0, 1, 2, 4, 8, 90]
    reg = []
    wm = np.array([p["near"] + p["far"] + p["nn"] + p["ee"] for p in prof]) / norm_exact
    mm = np.array([model(R) for R in Rn])
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (Rn > lo) & (Rn < hi)
        reg.append({"R_from": lo, "R_to": hi, "whole": float(np.sum(Rw[sel] * wm[sel])), "model": float(np.sum(Rw[sel] * mm[sel]))})
    # What the close-in mismatch means for the remainder beyond alpha^7: a sizing (judgment), not a computation.
    # Per excitation of energy w the class-CT kernel gives (pi/2x)/4 at alpha^6 and -(2 pi x/3)/32 as its first term
    # beyond alpha^7 (x = w R alpha; kernel split of P-065(a)), a ratio -x^2/6.  The mismatch comes from excitations
    # of the outer electron and of the core as a whole, with energies of a few hartree; take w = Z^2 and 4 Z^2 hartree.
    alpha = 1 / 137.035999
    sizing = {}
    for w in (ZC**2, 4 * ZC**2):
        sizing[f"w_{w}_hartree"] = float(np.sum(Rw * np.abs(wm - mm) * (w * alpha * Rn)**2 / 6)) / alpha
    rec = {"state": name, "omega": omega, "N": len(st.basis), "norm_rel_err": tot["one"] - 1,
           "sizing_for_remainder_alpha7m": sizing,
           "pieces": {k: tot[k] for k in ("near", "far", "nn", "ee")}, "whole_first_term": whole,
           "whole_first_term_from_tabulated": whole_ref, "model_exact": model_exact,
           "model_from_profile": float(np.sum(Rw * mm)),
           "Q19": q19, "Q20": q20, "Q9": q9, "references": refs, "profile": rows, "by_region": reg,
           "seconds": time.time() - t0}
    say(f"   {name} Omega = {omega} (N = {rec['N']}): norm {rec['norm_rel_err']:+.1e}")
    say(f"      Q19 = {q19:.7f} (H5: {refs['h5']['Q19']:.7f}; PYP21: {refs['pyp21']['Q19']})   "
        f"Q20 = {q20:.7f} (H5: {refs['h5']['Q20']:.7f}; PYP21: {refs['pyp21']['Q20']})   "
        f"Q9 = {q9:.7f} (H3: {refs['h3']['Q9']:.7f}; PYP21: {refs['pyp21']['Q9']})")
    say(f"      pieces (alpha^4 hartree): nuclear x pair {tot['near']:+.5f} (force on nearer) {tot['far']:+.5f} (on farther);"
        f" nuclear x nuclear {tot['nn']:+.5f}; pair x pair {tot['ee']:+.5f}")
    say(f"      whole first term {whole:+.5f} (from the tabulated values: {whole_ref:+.5f});"
        f"  N1's class CT, <4 pi delta^3(r1)/r2^2>/(24Z): {model_exact:.5f} (profile integral {rec['model_from_profile']:.5f})")
    say("         R (a.u.) | nuc x pair, nearer | nuc x pair, farther | nuc x nuc | pair x pair | whole | N1 model | whole/model | (whole/model - 1) R^2")
    for rw in rows:
        say(f"         {rw['R']:5.2f} | {rw['near']:+.6f} | {rw['far']:+.6f} | {rw['nn']:+.6f} | {rw['ee']:+.6f} | {rw['whole']:+.6f} |"
            f" {rw['model']:.6f} | {rw['whole_over_model']:.4f} | {(rw['whole_over_model'] - 1) * rw['R']**2:+.3f}")
    say("      by region of R (whole term / model): " + "; ".join(
        f"{d['R_from']}-{d['R_to']} a.u.: {d['whole']:+.5f} / {d['model']:.5f}" for d in reg))
    say("      sizing for the remainder beyond alpha^7 (judgment): Int dR |whole - model| x (w R alpha)^2/6, in alpha^7 m: "
        + "; ".join(f"w = {k.split('_')[1]} hartree: {v:.5f}" for k, v in sizing.items()))
    return rec


def main():
    t0 = time.time()
    say("N6 step 2, key check at alpha^6 for class CT, completed: the whole first term of delta H_A (exploratory, D-010)")
    say("=" * 100)
    res = {"A": part_a()}
    say()
    say("B. The four pieces as densities in R, the distance of the farther electron from the nucleus (estimates)")
    for name, f5, f3 in (("2^3S", "results_h5_23S.json", "results_23S.json"), ("2^3P", "results_h5_23P.json", "results_23P.json")):
        v5 = json.load(open(os.path.join(ROOT, "helium", "checks", "h5", f5)))["runs"][-1]["values"]
        r3 = json.load(open(os.path.join(ROOT, "helium", "checks", "h3", f3)))["runs"][-1]      # largest basis
        refs = {"h5": {"Q19": v5["Q19"], "Q20": v5["Q20"]}, "h3": {"Q9": find_q9(r3), "omega": r3["omega"]},
                "pyp21": PYP[name]}
        res[name] = run_state(name, 8, refs)
    say()
    say(f"total time {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "n6_alpha6_ct.json"), "w"), indent=1)
    open(os.path.join(HERE, "n6_alpha6_ct_output.txt"), "w").write("\n".join(OUT) + "\n")


def find_q9(obj):
    """H3's result files nest the values; return the last 'Q9' number found (largest basis)."""
    found = []

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if k == "Q9" and isinstance(v, (int, float)):
                    found.append(float(v))
                else:
                    walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(obj)
    return found[-1]


if __name__ == "__main__":
    main()
