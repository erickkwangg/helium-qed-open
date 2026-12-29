"""W5 stage D6, part 3: E_2 of E_SE's high-energy part (the seagull with two transverse photons).

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D6; section 21g records this
part). Derived here without using the printed E_2 or H_2 (PYP21r = arXiv:2012.00503v2, lines 1315-1357).
Not blind: before writing this script I had read the printed E_2 and had noted (NOTES 21e item 1, from
reasoning only) that (1 + kappa)^2 suggests twice the printed kappa factor. This script is the test of
that reading; it is pushed before its comparison.

What E_2 is. Electron 1 couples twice to the transverse photon field through the magnetic vertex of
delta H_1 (PYP21r trafo3, line 289), -(e/4)(1 + kappa) sigma^{ij} B^{ij} = -(e/2)(1 + kappa) sigma^{ab} d^a A^b,
and electron 2 once through the seagull e^2 A^2/2 of pi^2/2. The part linear in kappa is E_2; the
(1 <-> 2) term has the roles of the electrons exchanged.

Two methods (m = 1, e^2 = 4 pi alpha):
  (a) Time-ordered perturbation theory in Fock space, explicitly. Two photon modes k1 != k2 with
      couplings V = g (1 + kappa) sum_j (u_j a_j + ub_j a_j^dagger)/sqrt(2 k_j), g = -e/2, and
      S = (e^2/2) sum_{jl} s_jl (w_j a_j + wb_j a_j^dagger)(w_l a_l + wb_l a_l^dagger)/sqrt(2 k_j 2 k_l), s_12 = eps1.eps2.
      E^(3) = <0| H R H R H |0>, R = -1/(n1 k1 + n2 k2) on states with photons (the large-k limit:
      E0 - H0 is dropped against k, which is the leading order of E_2), computed with explicit 9 x 9
      matrices. The part with one coupling of each mode at electron 1, the seagull once with s_12, and one
      power of kappa is kept. Absorption and emission phases (u vs ub, w vs wb) differ by k -> -k, which the
      integration over k undoes, so they are then identified. The pair {k1, k2} is one unordered pair of
      modes; the continuum sum is (1/2) int int.
  (b) The static-field energy: the magnetic vertex makes electron 1 a static source; each mode is
      displaced, <a_j> = -lambda_j/(sqrt(2 k_j) k_j), so its field is A_j = -lambda_j/k_j^2 with
      lambda_j = g (1 + kappa) u_j; electron 2's energy is (e^2/2) sum_jl s_jl w_j w_l A_j A_l.
  Both must give the same coefficient of u1 u2 w1 w2 s_12 / (k1^2 k2^2); the script checks that.
  Then: u_j -> the magnetic vertex sigma^{ab} (i k_j^a) eps_j^b, the polarization sums
  delta_perp(k1), delta_perp(k2), the spin trace <sigma^{rn} sigma^{sm}> = delta^rs delta^nm - delta^rm delta^ns
  (the spin-independent part; the single-spin part is fine structure), done with explicit components in
  d = 3, 4, 5, 6, and the transfer q = k1 + k2. The remaining integral is the one-loop massless bubble,
  int d^dk/(2 pi)^d (k.(q - k))/(k^2 (q - k)^2) = (q^2/2) B(q) (the k^2 and (q - k)^2 parts are scaleless),
  B(q) = Gamma(2 - d/2) Gamma(d/2 - 1)^2/((4 pi)^(d/2) Gamma(d - 2)) q^(d - 4), which is 1/(8 q) at d = 3.

Checks: (a) = (b); the tree-level (kappa^0) part of the same Fock calculation equals the static field
energy with (1 + kappa) -> 1 (so the kappa-linear part is 2 kappa times it); the spin trace in d = 3
with Pauli matrices; the contraction's d-form on four dimensions; B(q) at d = 3 against the elementary
integral 1/(8q).

Output: helium/w5/d6_e2_output.txt and d6_e2.json.  Run: python helium/w5/d6_e2.py  (about 10 s)
This script compares nothing with the printed E_2; compare_d6e.py does that, after this output is pushed.
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d6_e9_e11 as d6  # noqa: E402

KAP = d6.KAP
I = sp.I
DSYM = sp.Symbol("d")


def fock(n_max=2):
    """a_1, a_2 on the two-mode space with occupations 0..n_max (index = n1*(n_max+1) + n2)."""
    m = n_max + 1
    a = sp.zeros(m)
    for n in range(1, m):
        a[n - 1, n] = sp.sqrt(n)
    one = sp.eye(m)
    a1 = sp.Matrix(sp.kronecker_product(a, one))
    a2 = sp.Matrix(sp.kronecker_product(one, a))
    return a1, a2, m


def method_a():
    k1, k2 = sp.symbols("k1 k2", positive=True)
    g, e2 = sp.symbols("g e2")
    u1, u2, ub1, ub2, w1, w2, wb1, wb2, s12 = sp.symbols("u1 u2 ub1 ub2 w1 w2 wb1 wb2 s12")
    a1, a2, m = fock(2)
    ad1, ad2 = a1.T, a2.T
    V = g * (1 + KAP) * ((u1 * a1 + ub1 * ad1) / sp.sqrt(2 * k1) + (u2 * a2 + ub2 * ad2) / sp.sqrt(2 * k2))
    A1 = (w1 * a1 + wb1 * ad1) / sp.sqrt(2 * k1)
    A2 = (w2 * a2 + wb2 * ad2) / sp.sqrt(2 * k2)
    S = (e2 / 2) * (A1 * A1 + A2 * A2 + s12 * (A1 * A2 + A2 * A1))
    H = V + S
    N = m * m
    Rm = sp.zeros(N)
    for idx in range(N):
        n1, n2 = divmod(idx, m)
        if n1 + n2 > 0:
            Rm[idx, idx] = -1 / (n1 * k1 + n2 * k2)
    vac = sp.zeros(N, 1)
    vac[0] = 1
    E3 = sp.expand((vac.T * H * Rm * H * Rm * H * vac)[0])
    # keep: s12 once, one electron-1 coupling of each mode, linear in kappa
    poly = sp.Poly(E3, u1, u2, ub1, ub2, s12, KAP)
    keep = 0
    tree = 0
    for mon, coef in poly.terms():
        eu1, eu2, eub1, eub2, es, ek = mon
        if es == 1 and eu1 + eub1 == 1 and eu2 + eub2 == 1:
            term = coef * u1 ** eu1 * ub1 ** eub1 * u2 ** eu2 * ub2 ** eub2 * s12
            if ek == 1:
                keep += term
            elif ek == 0:
                tree += term
    ident = {ub1: u1, ub2: u2, wb1: w1, wb2: w2}
    keep = sp.factor(sp.simplify(keep.subs(ident)))
    tree = sp.factor(sp.simplify(tree.subs(ident)))
    return keep, tree, (k1, k2, g, e2, u1, u2, w1, w2, s12)


def method_b(syms):
    k1, k2, g, e2, u1, u2, w1, w2, s12 = syms
    lam1, lam2 = g * (1 + KAP) * u1, g * (1 + KAP) * u2
    A1, A2 = -lam1 / k1 ** 2, -lam2 / k2 ** 2
    # (e^2/2) sum_jl s_jl w_j w_l A_j A_l: the cross terms (j != l) carry s12
    cross = (e2 / 2) * 2 * s12 * w1 * w2 * A1 * A2
    kap1 = sp.expand(cross).coeff(KAP, 1)
    kap0 = sp.expand(cross).coeff(KAP, 0)
    return sp.factor(kap1), sp.factor(kap0)


def contraction(d):
    """sum over pol and spin: sigma^{rn} (i k1^r) sigma^{sm} (i k2^s) dperp^{in}(k1) dperp^{im}(k2) with
    <sigma^{rn} sigma^{sm}> = delta^rs delta^nm - delta^rm delta^ns; returns it as a function of the vectors."""
    k1, k2 = d6.vec("a", d), d6.vec("b", d)
    dot = lambda x, y: sum(p * q for p, q in zip(x, y))  # noqa: E731
    k1s, k2s = dot(k1, k1), dot(k2, k2)
    P1 = [[(1 if i == j else 0) - k1[i] * k1[j] / k1s for j in range(d)] for i in range(d)]
    P2 = [[(1 if i == j else 0) - k2[i] * k2[j] / k2s for j in range(d)] for i in range(d)]
    tot = 0
    rng = range(d)
    for r in rng:
        for n in rng:
            for s_ in rng:
                for mm in rng:
                    tr = (1 if (r == s_ and n == mm) else 0) - (1 if (r == mm and n == s_) else 0)
                    if tr == 0:
                        continue
                    pp = sum(P1[i][n] * P2[i][mm] for i in rng)
                    tot += tr * (I * k1[r]) * (I * k2[s_]) * pp
    tot = sp.cancel(sp.together(tot))
    ratio = sp.cancel(tot / dot(k1, k2))
    return ratio


def spin_trace_d3():
    S = d6.clifford(3)
    ok = True
    for r in range(3):
        for n in range(3):
            for s_ in range(3):
                for mm in range(3):
                    if r == n or s_ == mm:
                        continue
                    t = (d6.sig2(S, r, n) * d6.sig2(S, s_, mm)).trace() / 2
                    exp = (1 if (r == s_ and n == mm) else 0) - (1 if (r == mm and n == s_) else 0)
                    ok &= sp.simplify(t - exp) == 0
    return bool(ok)


def bubble(d):
    return sp.gamma(2 - d / 2) * sp.gamma(d / 2 - 1) ** 2 / ((4 * sp.pi) ** (d / 2) * sp.gamma(d - 2))


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D6, part 3: E_2, the seagull with two transverse photons (derived; the printed E_2 not used)")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    checks = {}
    keep, tree, syms = method_a()
    kb1, kb0 = method_b(syms)
    k1, k2, g, e2, u1, u2, w1, w2, s12 = syms
    out(f"(a) Fock space, kappa-linear part per unordered pair of modes: {keep}")
    out(f"(a) Fock space, tree-level part: {tree}")
    out(f"(b) static field, kappa-linear part: {kb1}; tree-level part: {kb0}")
    checks["fock_equals_static_kappa1"] = sp.simplify(keep - kb1) == 0
    checks["fock_equals_static_tree"] = sp.simplify(tree - kb0) == 0
    checks["kappa_linear_is_2kappa_times_tree"] = sp.simplify(keep - 2 * tree) == 0
    checks["spin_trace_d3"] = spin_trace_d3()
    cvals = {}
    for d in (3, 4, 5, 6):
        cvals[d] = contraction(d)
    out(f"spin-traced, polarization-summed vertex product / (k1.k2), d = 3..6: {cvals}")
    checks["contraction_is_-(d-1)"] = all(sp.simplify(cvals[d] + (d - 1)) == 0 for d in cvals)
    B3 = sp.simplify(bubble(sp.Integer(3)))
    checks["bubble_d3_is_1/(8q)"] = sp.simplify(B3 - sp.Rational(1, 8)) == 0
    # assemble per seagull assignment: E = (1/2) int int keep(u u -> contraction)/(k1^2 k2^2 normalisation)
    # keep = C * g^2 e2 u1 u2 w1 w2 s12 / (k1^2 k2^2), the coefficient of kappa
    # keep and kb1 are the coefficients of kappa (kappa itself is restored below)
    C = sp.simplify(keep / (g ** 2 * e2 * u1 * u2 * w1 * w2 * s12 / (k1 ** 2 * k2 ** 2)))
    out(f"coefficient C of kappa g^2 e^2 u1 u2 w1 w2 s12/(k1^2 k2^2) per unordered pair: {C}")
    checks["C_is_a_number"] = C.free_symbols == set()
    e = sp.Symbol("e", positive=True)
    # continuum: (1/2) int int; vertex product summed -> -(d - 1)(k1.k2); g^2 = e^2/4; w1 w2 -> e^{i(k1+k2).r2}
    # kernel in q = k1 + k2: (1/2) C (e^2/4) e^2 kappa (-(d - 1)) int (k.(q - k))/(k^2 (q - k)^2) = ... (q^2/2) B(q)
    dd = sp.Integer(3)
    coef_q = sp.Rational(1, 2) * C * (e ** 2 / 4) * e ** 2 * (-(dd - 1)) * sp.Rational(1, 2) * B3   # times kappa q
    al = sp.Symbol("alpha", positive=True)
    val = sp.simplify(coef_q.subs(e, sp.sqrt(4 * sp.pi * al)) * al / (2 * sp.pi))     # kappa = alpha/(2 pi) at d = 3
    per = sp.simplify(val / (sp.pi * al ** 3))
    out(f"one seagull assignment: H = {per} pi alpha^3 q;  with (1 <-> 2): H_2 = {2 * per} pi alpha^3 q (d = 3, kappa = alpha/(2 pi))")
    all_ok = all(checks.values())
    out(f"checks: {checks}")
    out(f"all checks pass: {all_ok}")
    res = {
        "stage": "D6 part 3",
        "fock_kappa_linear_per_pair": str(keep),
        "fock_tree_per_pair": str(tree),
        "static_kappa_linear": str(kb1),
        "contraction_over_k1k2": {str(d): str(v) for d, v in cvals.items()},
        "H2_over_pi_alpha3_q_per_assignment": str(per),
        "H2_over_pi_alpha3_q": str(2 * per),
        "checks": {k: bool(v) for k, v in checks.items()},
        "all_checks_pass": bool(all_ok),
        "units": "m = 1, e^2 = 4 pi alpha, kappa = alpha/(2 pi) (d = 3); H_2 in pi alpha^3 q (momentum space, q = |q|)",
        "inputs": ["PYP21r trafo3 line 289 (the magnetic vertex), pi^2/2 (the seagull)", "d6_e9_e11.py (Clifford matrices, vectors)"],
    }
    (HERE / "d6_e2.json").write_text(json.dumps(res, indent=1) + "\n")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d6_e2_output.txt").write_text("\n".join(lines) + "\n")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
