#!/usr/bin/env python3
"""W5 stage D10 part 5, step 2: the sigma1.sigma2 q^2 block of E_SE^B in the second regularization R2 (NOTES 35d,
36d, 36h). It derives the last assumption of the preview (d10_r2_ee_preview.py), B: the block's soft region below K.
Internal: no printed value is read.

    python helium/w5/d10_r2_ss_block.py      # writes d10_r2_ss_block.json and _output.txt (seconds)

The block's two sources with a pole are the low-energy tail (E_L1 with the Fermi contact term H_F of H^(4)) and H_9
(the one-loop slope vertex on one electron with the photon exchange between the electrons); the rest of the block is
pole-free (d10_pole_map.json) and the same at d = 3 in both schemes. In R2 the block is

    H_9(mu) - S_block(mu, K) + T_block(Lambda, K) + (pole-free group),

with H_9(mu) from D6's kernel at d = 3 and step 1's form factors at photon mass (the preview's check
A_from_D6_kernel), T_block the d = 3 tail, and S_block the part of the same amplitude with photon momenta below K,
from the NR theory with the massive Feynman-gauge photon. Derived here:
  B1. The soft loop on electron a sees the rest of H^(4) as a potential. For a potential f(r1, r2) Sigma, Sigma a
      constant spin matrix (H_F = -(pi alpha/3) sigma1^ij sigma2^ij delta^3(r) at d = 3), every identity step 1 used
      holds on a generic two-electron function, with nabla_a^2 f Sigma in place of nabla^2 V: [p_a, [f Sigma, p_a]] =
      (nabla_a^2 f) Sigma, [H, e^{ik.r_a}] = e^{ik.r_a}(k.p_a + k^2/2) with H = p1^2/2 + p2^2/2 + f Sigma, the current
      conservation (1/2){k.p_a, e^{ik.r_a}} = [H, e^{ik.r_a}], and [k.p_a, [f Sigma, k.p_a]] = (k.nabla_a)^2 f Sigma.
      So the transverse, longitudinal and scalar parts of step 1 carry over: S_block = c_T(3) S(mu, K), where c_T(d)
      is the coefficient that turns sum_a [p_a, [H_F, p_a]] into the block (D4's tail coefficient 2/d, read from
      d4_low_energy.json), and T_block = c_T(3) T(Lambda, K).
  B2. The soft photon's own spin coupling -(e/2) sigma_a.B (g = 2, m = 1), absent from a spin-independent potential:
      (i) its cross term with the p.A coupling averages to zero over the polarizations and the direction of k
      (computed on the sphere); (ii) its square gives, at the term linear in H_F, the polarization average
      (2/3) k^2 delta^ij times (1/2)<[sigma_a^i, [H_F, sigma_a^i]]>/omega^2, with the k integral
      int_0^K k^4/omega^3 dk = K^2/2 + O(mu^2 ln mu): a power of K, with no ln K, no ln mu and no constant as
      mu -> 0. Its massless tail int_Lambda^K k dk = (K^2 - Lambda^2)/2 has the same K^2, so K^2 cancels in T - S;
      Lambda^2 is a power of the cutoff, dropped as in every low-energy part (no logarithm, no constant). Checked:
      the spin double commutator is not zero (sum_i [sigma1^i, [sigma1.sigma2, sigma1^i]] = -8 sigma1.sigma2), so
      the power term is there and only its form makes it harmless.
Then the block in R2 is compared with D7's block (from the pole map, as the preview): they must agree.
Not covered: recoil in the soft region (leading order in 1/m, as step 1); terms of second order in H^(4).
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def b1_two_electron_identities():
    co = sp.symbols("X1 Y1 Z1 X2 Y2 Z2", real=True)
    r1, r2 = co[:3], co[3:]
    k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
    Sig = sp.Symbol("Sigma")  # a constant spin matrix: commutes with every orbital operator
    g = sp.Function("g")(*co)
    f = sp.Function("f")(*co)
    pc = lambda h, c: -sp.I * sp.diff(h, c)  # noqa: E731
    H = lambda h: -sum(sp.diff(h, c, 2) for c in co) / 2 + f * Sig * h  # noqa: E731
    out = {}
    for name, ra in (("electron 1", r1), ("electron 2", r2)):
        # [p_a^i, [f Sigma, p_a^i]] summed over i = (nabla_a^2 f) Sigma
        comm = sum(pc(f * Sig * pc(g, c) - pc(f * Sig * g, c), c) - (f * Sig * pc(pc(g, c), c) - pc(f * Sig * pc(g, c), c))
                   for c in ra)
        lap = sum(sp.diff(f, c, 2) for c in ra)
        ok1 = sp.simplify(sp.expand(comm - lap * Sig * g)) == 0
        rho = sp.exp(sp.I * (k1 * ra[0] + k2 * ra[1] + k3 * ra[2]))
        kp = lambda h: sum(kv * pc(h, c) for kv, c in zip((k1, k2, k3), ra))  # noqa: E731
        lhs = H(rho * g) - rho * H(g)
        ok2 = sp.simplify(sp.expand((lhs - rho * (kp(g) + (k1**2 + k2**2 + k3**2) / 2 * g)) / rho)) == 0
        anti = (kp(rho * g) + rho * kp(g)) / 2
        ok3 = sp.simplify(sp.expand((anti - lhs) / rho)) == 0
        dd = kp(f * Sig * kp(g)) - kp(kp(f * Sig * g)) - (f * Sig * kp(kp(g)) - kp(f * Sig * kp(g)))
        kd = lambda h: sum(kv * sp.diff(h, c) for kv, c in zip((k1, k2, k3), ra))  # noqa: E731
        ok4 = sp.simplify(sp.expand(dd - kd(kd(f)) * Sig * g)) == 0
        out[name] = {"[p,[fS,p]]": ok1, "[H,rho]": ok2, "current_conservation": ok3, "[k.p,[fS,k.p]]": ok4}
    return out


def b2_spin_coupling():
    th, ph = sp.symbols("theta phi", real=True)
    kh = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
    # two transverse polarizations
    e1 = sp.Matrix([sp.cos(th) * sp.cos(ph), sp.cos(th) * sp.sin(ph), -sp.sin(th)])
    e2 = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0])
    avg = lambda f_: sp.simplify(sp.integrate(sp.integrate(f_ * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)) / (4 * sp.pi))  # noqa: E731
    # (k x eps) for unit k: kh x eps; the cross term sum_eps eps_i (kh x eps)_j, and the square sum (kh x eps)_i (kh x eps)_j
    cross = sp.zeros(3)
    sq = sp.zeros(3)
    for e in (e1, e2):
        n = kh.cross(e)
        cross += e * n.T
        sq += n * n.T
    cross_avg = cross.applyfunc(avg)
    sq_avg = sq.applyfunc(avg)
    ok_cross = cross_avg == sp.zeros(3)
    ok_sq = sp.simplify(sq_avg - sp.Rational(2, 3) * sp.eye(3)) == sp.zeros(3)
    # the k integral of the H_F-linear term: k^2 (from |k x eps|^2) * k^2 dk / omega (measure) / omega^2
    k, K, mu, Lam = sp.symbols("k K mu Lambda", positive=True)
    om = sp.sqrt(k**2 + mu**2)
    I_soft = sp.integrate(k**4 / om**3, (k, 0, K))
    I_soft = sp.expand_log(sp.simplify(I_soft.replace(sp.asinh, lambda a: sp.log(a + sp.sqrt(a**2 + 1)))), force=True)
    ser = sp.expand(sp.expand_log(sp.series(I_soft, mu, 0, 1).removeO(), force=True))
    ok_power = sp.simplify(ser - K**2 / 2) == 0
    I_tail = sp.integrate(k**4 / k**3, (k, Lam, K))
    ok_tail = sp.simplify(I_tail - (K**2 - Lam**2) / 2) == 0
    diff_TS = sp.expand(I_tail - ser)  # K^2 cancels; -Lambda^2/2 is left
    ok_cancel = sp.simplify(diff_TS + Lam**2 / 2) == 0
    # the spin double commutator sum_i [s1^i, [s1.s2, s1^i]] = -8 s1.s2 (explicit 4 x 4 matrices)
    s = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
    I2 = sp.eye(2)
    kr = lambda A, B: sp.Matrix(sp.BlockMatrix([[A[i, j] * B for j in range(2)] for i in range(2)]))  # noqa: E731
    s1 = [kr(si, I2) for si in s]
    s2 = [kr(I2, si) for si in s]
    ss = sum((s1[i] * s2[i] for i in range(3)), sp.zeros(4))
    dc = sum((s1[i] * (ss * s1[i] - s1[i] * ss) - (ss * s1[i] - s1[i] * ss) * s1[i] for i in range(3)), sp.zeros(4))
    ok_spin = sp.simplify(dc + 8 * ss) == sp.zeros(4)
    return {"cross_term_averages_to_zero": ok_cross, "square_average_2/3": ok_sq,
            "soft_integral_is_K^2/2_as_mu_to_0": ok_power, "tail_integral": ok_tail,
            "K^2_cancels_in_T_minus_S": ok_cancel, "spin_double_commutator_is_-8_s1s2": ok_spin,
            "soft_integral": str(ser), "tail_minus_soft": str(diff_TS)}


def main(outdir=HERE):
    chk = {}
    b1 = b1_two_electron_identities()
    for name, d_ in b1.items():
        for k_, v in d_.items():
            chk[f"B1_{name}_{k_}"] = bool(v)
    b2 = b2_spin_coupling()
    for k_ in ("cross_term_averages_to_zero", "square_average_2/3", "soft_integral_is_K^2/2_as_mu_to_0", "tail_integral",
               "K^2_cancels_in_T_minus_S", "spin_double_commutator_is_-8_s1s2"):
        chk["B2_" + k_] = bool(b2[k_])
    # the block's coefficient c_T(d) of sum_a [p_a,[H_F,p_a]] (D4's tail, s1s2 q^2 part), at d = 3
    D, qq, s1s2 = sp.symbols("d qq s1s2")
    d4 = json.loads((HERE / "d4_low_energy.json").read_text())
    EL1 = sp.sympify(d4["H_L1"]["ee_exact_in_d_over_alpha2_I_eps"],
                     locals={"d": D, "qq": qq, "s1s2": s1s2, "P1P2": sp.Symbol("P1P2"), "P1q": sp.Symbol("P1q"),
                             "P2q": sp.Symbol("P2q")})
    cT3 = sp.simplify((sp.expand(EL1).coeff(s1s2) / qq).subs(D, 3))
    # step 1's S and T, and H_9(mu) from the preview (D6's kernel at d = 3 with step 1's form factors)
    r1 = json.loads((HERE / "d10_r2_hydrogen.json").read_text())
    pv = json.loads((HERE / "d10_r2_ee_preview.json").read_text())
    lnmu, lnK, lnLam = sp.symbols("ln_mu ln_K ln_Lambda")
    loc = {"ln_mu": lnmu, "ln_K": lnK, "ln_Lambda": lnLam}
    S = sp.sympify(r1["soft_S"], locals=loc)
    T = sp.sympify(r1["tail_T"], locals=loc)
    F1p_mu = sp.sympify(pv["F1p_mu"], locals=loc)
    F2p_mu = sp.sympify(pv["F2p_mu"], locals=loc)
    chk["preview_A_from_D6_kernel"] = bool(pv["checks"]["A_from_D6_kernel"])
    d6 = json.loads((HERE / "d6_e9_e11.json").read_text())
    f1p, f2p = sp.symbols("F1p F2p")
    c_ker = sp.sympify(d6["ee_kernel_over_e2"]["sigma1^ik sigma2^jk q^i q^j"], locals={"F1p": f1p, "F2p": f2p})
    H9_mu = sp.expand(4 * c_ker.subs({f1p: F1p_mu, f2p: F2p_mu}) / 3)
    S_block = sp.expand(cT3 * S)
    T_block = sp.expand(cT3 * T)
    pm = json.loads((HERE / "d10_pole_map.json").read_text())["blocks"]["B: s1s2 q^2"]["sources"]
    L, lnl = sp.symbols("L lnlambda")
    group = sp.sympify([s_ for s_ in pm if s_["source"].startswith("H_1")][0]["finite"])
    chk["group_is_pole_free"] = sp.sympify([s_ for s_ in pm if s_["source"].startswith("H_1")][0]["pole"]) == 0
    block_R2 = sp.expand(H9_mu - S_block + T_block + group)
    chk["ln_mu_and_ln_K_cancel"] = block_R2.coeff(lnmu) == 0 and block_R2.coeff(lnK) == 0
    tot = sp.expand(sum(sp.sympify(s_["finite"], locals={"L": L, "lnlambda": lnl}) for s_ in pm))
    lna = sp.Symbol("ln_alpha")
    D7_block = sp.expand(tot.subs({L: -4 * lna - 2 * sp.log(2), lnl: lnLam - 2 * lna}))
    chk["D7_block_has_no_ln_alpha"] = not D7_block.has(lna)
    equal = sp.simplify(block_R2 - D7_block) == 0
    # term by term (a reading): R2's sources against the d-dimensional ones
    by_source = {s_["source"]: s_ for s_ in pm}
    lines = ["W5 stage D10 part 5, step 2: the sigma1.sigma2 q^2 block in R2 (d10_r2_ss_block.py)",
             "Units: alpha^2 times sigma1.sigma2 q^2, as D7; Lambda = alpha^2 lambda in units of m. Internal.", "",
             "B1. Step 1's soft-region identities with a spin-dependent potential f(r1, r2) Sigma, both electrons: "
             + ", ".join(f"{n}: {all(d_.values())}" for n, d_ in b1.items()),
             f"B2. The soft photon's spin coupling: cross term with p.A averages to 0: {b2['cross_term_averages_to_zero']};"
             f" square's average 2/3: {b2['square_average_2/3']}; soft k integral -> {b2['soft_integral']} (mu -> 0);"
             f" tail minus soft = {b2['tail_minus_soft']} (no ln, no constant); spin double commutator -8 s1s2:"
             f" {b2['spin_double_commutator_is_-8_s1s2']}",
             "",
             f"c_T(3) (D4's tail coefficient 2/d at d = 3) = {cT3}",
             f"H_9 at photon mass (D6's kernel at d = 3): {H9_mu}   [d dimensions: {by_source['H_9']['finite']} + ({by_source['H_9']['pole']})/eps]",
             f"soft part below K, c_T(3) S: {S_block}",
             f"tail Lambda -> K, c_T(3) T: {T_block}   [d dimensions: {by_source['E_L']['finite']} + ({by_source['E_L']['pole']})/eps]",
             f"pole-free group (same in both schemes): {group}",
             f"R2 block = {block_R2}",
             f"D7 block (pole map, in Lambda) = {D7_block}",
             f"equal: {equal}",
             "",
             "Checks: " + ", ".join(f"{k_}: {'pass' if v else 'FAIL'}" for k_, v in chk.items()),
             f"All checks pass: {all(chk.values())}"]
    chk_all = all(chk.values())
    out = {"stage": "D10 part 5, step 2 (sigma1.sigma2 q^2 block)", "checks": chk, "all_checks_pass": bool(chk_all),
           "c_T_3": str(cT3), "H9_mu": str(H9_mu), "S_block": str(S_block), "T_block": str(T_block),
           "group": str(group), "R2_block": str(block_R2), "D7_block": str(D7_block), "R2_equals_D7": bool(equal),
           "B2_soft_integral": b2["soft_integral"], "B2_tail_minus_soft": b2["tail_minus_soft"],
           "inputs": ["d10_r2_hydrogen.json (S, T)", "d10_r2_ee_preview.json (F1'(mu), F2'(mu), check A)",
                      "d6_e9_e11.json (kernel)", "d4_low_energy.json (tail coefficient)", "d10_pole_map.json"]}
    (outdir / "d10_r2_ss_block.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "d10_r2_ss_block_output.txt").write_text(text + "\n")
    print(text)
    return 0 if chk_all else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
