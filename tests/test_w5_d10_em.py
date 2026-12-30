"""Tests of W5 stage D10 part 5, step 5b part 1 (helium/w5/d10_r2_em_cutoff.py): E_M = H_M1 + H_M2 in d = 3 with a
photon-momentum cutoff K, set beside step 5a's target U for the pi q block of the second regularization R2. All fast
(the script takes under 10 s)."""

import json
import pathlib
import subprocess
import sys

import mpmath
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
NAMES = ("ln_mu", "ln_K", "ln_Lambda", "lnq", "h2", "chi0", "ln_alpha")
LOC = {k: sp.Symbol(k) for k in NAMES}


def load(name):
    return json.loads((W5 / name).read_text())


def expr(s):
    return sp.sympify(s, locals=LOC)


def test_committed_checks_pass_and_values():
    r = load("d10_r2_em_cutoff.json")
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 17
    lnK, lnq, lnmu = LOC["ln_K"], LOC["lnq"], LOC["ln_mu"]
    ln2 = sp.log(2)
    # H_M1 unchanged; H_M2 with the cutoff is (4/3) ln(K/q) with no constant
    assert sp.simplify(expr(r["H_M1_R2"]) - (sp.Rational(-1, 3) + 4 * ln2 / 3)) == 0
    assert sp.expand(expr(r["H_M2_cutoff"]) - (4 * lnK / 3 - 4 * lnq / 3)) == 0
    assert expr(r["c_M2"]) == 0 and expr(r["I1p_0"]) == 0 and sp.Rational(r["I1_0"]) == sp.Rational(1, 16)
    # the rest of U is exactly -4 S (step 1's S)
    S = expr(load("d10_r2_hydrogen.json")["soft_S"])
    assert sp.expand(expr(r["rest_R"]) + 4 * S) == 0
    assert expr(r["rest_as_soft_region"]["delta_beyond_4S"]) == 0
    # U is read from step 5a's committed file
    assert r["U"] == load("d10_r2_chi_blocks.json")["piq_U_required"]
    assert sp.expand(expr(r["U"]) - (4 * lnmu / 3 - 4 * lnq / 3 + sp.Rational(7, 9))) == 0
    # the controls leave ln q
    assert expr(r["controls"]["without_k1_ln_k1"]).has(lnq)
    assert expr(r["controls"]["d_dimensional_ln_q"]).has(lnq)


def test_I_of_s_by_direct_quadrature():
    """The committed closed form I1(s) = I(s)/q^(1+s) (via D4's G with s as an analytic regulator) against a direct
    quadrature of int d^3k/(2pi)^3 sin^2(theta) k^(s-2)/|q - k|^2 at q = 1, s = 0.3 and -0.3 (the integral converges
    for -1 < s < 1). The angle is integrated numerically, not in closed form."""
    r = load("d10_r2_em_cutoff.json")
    s = sp.Symbol("s")
    I1 = sp.sympify(r["I1_of_s"], locals={"s": s})
    assert sp.simplify(I1 - I1.subs(s, -s)) == 0          # even in s, so I1'(0) = 0
    with mpmath.workdps(20):
        def A(k):
            return mpmath.quad(lambda c: (1 - c * c) / (1 + k * k - 2 * k * c), [-1, 0, 1])
        for sv in ("0.3", "-0.3"):
            sv = mpmath.mpf(sv)
            num = mpmath.quad(lambda k: k**sv * A(k), [0, mpmath.mpf(1) / 2, 1, 2, mpmath.inf]) / (4 * mpmath.pi**2)
            exact = mpmath.mpf(sp.N(I1.subs(s, sp.Float(str(sv), 30)), 25))
            assert abs(num - exact) < mpmath.mpf(10) ** -12, (sv, num, exact)


def test_pi_q_block_closes_with_the_soft_region_in_the_grad_V_squared_ratio():
    """A second route, from committed JSON only: R2's pi q block assembled with E_M at the cutoff and the hard
    (grad V)^2 row's soft region taken in its own ratio, -2 x Z^2/r1^4's whole soft region (H_L1 + H_L2 included),
    equals D7's pi q block. Negative control: the soft region of step 5a (no H_L part in pi q) misses by 4 S."""
    chi = load("d10_r2_chi_blocks.json")
    em = load("d10_r2_em_cutoff.json")
    s1 = load("d10_r2_hydrogen.json")
    s3a = load("d10_r2_l3_soft.json")["per_word"]
    pm = load("d10_pole_map.json")["blocks"]["B: piq"]["sources"]
    S, T = expr(s1["soft_S"]), expr(s1["tail_T"])
    n = chi["word_content"]
    soft_w = {w: expr(s3a[w]["soft"]) for w in n}
    c0hl = {x: sp.Rational(chi["c0"][x]["H_L1+H_L2"]) for x in ("NN", "q")}
    c0 = {x: sp.Rational(chi["c0"][x]["total"]) for x in ("NN", "q")}
    soft_NN = c0hl["NN"] * S + sum(sp.Rational(n[w]["NN"]) * soft_w[w] for w in n)
    soft_q_ratio = -2 * soft_NN
    soft_q_5a = c0hl["q"] * S + sum(sp.Rational(n[w]["q"]) * soft_w[w] for w in n)
    H12 = sp.Rational([x for x in pm if x["source"] == "H_12"][0]["finite"])
    chi_R2 = expr(chi["chi_R2"])
    EM = expr(em["H_M1_R2"]) + expr(em["H_M2_cutoff"])
    D7q = expr(chi["D7_blocks_at_Lambda"]["q"])
    R2q = sp.expand(H12 + LOC["h2"] - 2 * chi_R2 + c0["q"] * T + EM - soft_q_ratio)
    assert sp.simplify(sp.expand(R2q - D7q)) == 0
    bad = sp.expand(H12 + LOC["h2"] - 2 * chi_R2 + c0["q"] * T + EM - soft_q_5a)
    assert sp.simplify(sp.expand(bad - D7q - 4 * S)) == 0


def test_rerun_reproduces_committed_files(tmp_path):
    subprocess.run([sys.executable, str(W5 / "d10_r2_em_cutoff.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True)
    for f in ("d10_r2_em_cutoff.json", "d10_r2_em_cutoff_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f


def test_part_2a_transverse_soft_region_committed_and_rerun(tmp_path):
    """Step 5b part 2a (d10_r2_em_soft_transverse.py): the transverse soft region of E_M is 4 x step 1's transverse
    part, so the longitudinal and scalar modes must give 4 x step 1's 1/18; the rerun reproduces both files."""
    r = load("d10_r2_em_soft_transverse.json")
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 13
    lnK, lnmu = LOC["ln_K"], LOC["ln_mu"]
    assert sp.expand(expr(r["T_M_transverse"]) - sp.Rational(4, 3) * (lnK - lnmu + sp.log(2) - 1)) == 0
    assert sp.Rational(r["L_M_longitudinal_and_scalar_required"]) == sp.Rational(2, 9)
    assert sp.Rational(r["step1_longitudinal_and_scalar_constant"]) == sp.Rational(1, 18)
    # T_M + L_M = 4 S, the soft region step 5b part 1 needs
    S = expr(load("d10_r2_hydrogen.json")["soft_S"])
    assert sp.expand(expr(r["T_M_transverse"]) + sp.Rational(2, 9) - 4 * S) == 0
    subprocess.run([sys.executable, str(W5 / "d10_r2_em_soft_transverse.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True)
    for f in ("d10_r2_em_soft_transverse.json", "d10_r2_em_soft_transverse_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f


def test_part_2a_prime_dropped_terms_committed_and_rerun(tmp_path):
    """Step 5b part 2a' (d10_r2_em_dropped.py), as applied once: 12 of 13 checks pass; check 1b (the k2^-2 term only
    from the seagull-in-the-middle orderings) fails, a finding recorded in NOTES 42h: half of it comes from the four
    mixed orderings. Items 3 and 4 use the total: ln K cancels, and U - E_M(six orderings) = -L_M = -2/9."""
    r = load("d10_r2_em_dropped.json")
    failed = sorted(k for k, v in r["checks"].items() if not v)
    assert len(r["checks"]) == 13 and failed == ["1b_it_comes_from_the_seagull_in_the_middle_orderings_only"]
    mid = {(t["word"], t["k2_power"]): t["coefficient"] for t in r["dropped_seagull_in_the_middle"]}
    mix = {(t["word"], t["k2_power"]): t["coefficient"] for t in r["dropped_mixed"]}
    k1 = sp.Symbol("k1", positive=True)
    assert sp.sympify(mid[("ASXB", -2)], locals={"k1": k1}) == sp.sympify(mix[("ASXB", -2)], locals={"k1": k1}) \
        == -2 / k1
    assert sp.simplify(sp.sympify(r["lnK_kept"], locals={"k1": k1}) + sp.sympify(r["lnK_dropped"], locals={"k1": k1})) == 0
    lnmu, lnq = LOC["ln_mu"], LOC["lnq"]
    assert sp.expand(expr(r["E_M_six_orderings_transverse"]) - (4 * lnmu / 3 - 4 * lnq / 3 + 1)) == 0
    assert sp.Rational(r["U_minus_E_M_six"]) == -sp.Rational(2, 9) == -sp.Rational(r["L_M"])
    proc = subprocess.run([sys.executable, str(W5 / "d10_r2_em_dropped.py"), "--outdir", str(tmp_path)],
                          capture_output=True)
    assert proc.returncode == 1        # the failed check 1b, as committed
    for f in ("d10_r2_em_dropped.json", "d10_r2_em_dropped_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
