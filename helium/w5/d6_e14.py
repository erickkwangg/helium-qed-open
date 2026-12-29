"""W5 stage D6, part 1b: E_14 of E_SE's high-energy part, from the Dirac spinors.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D6; section 20 records this
part). Derived here without using the printed H_14:

  E_14 is the instantaneous Coulomb exchange between the two electrons (Coulomb gauge, D_00 = 1/|q|^2)
  in which one vertex is the tree-level second-order part of the charge vertex (Darwin and spin-orbit)
  and the other is the anomalous-moment part, kappa = F2(0), of the same vertex. With free Dirac
  spinors normalized u^dagger u = 1 (helium/w5/d6_e9_e11.py, whose bilinears are checked in
  d = 3, 4, 5), the charge vertex of an electron is
      Gamma^0 = J^0 - (kappa/4) T^0,  J^0 = 1 + J^0_(2) + ...,  T^0 = q^2 + 2 i sigma^{ij} q^j p^i + ...,
  q = p' - p. The Coulomb potential between the electrons is U = e^2 Gamma_1^0 Gamma_2^0 / |q|^2
  (repulsive; electron 2 absorbs -q). E_14 is the part of it linear in kappa that is the product of
  two second-order vertex pieces:
      U_14 = (e^2/|q|^2) (-kappa/4) [ T_1^0 J_2^0_(2) + J_1^0_(2) T_2^0 ]    (both diagrams).
  The other kappa-linear pieces of the same exchange (T^0 at fourth order times 1) are single-vertex
  1/m^4 terms; they belong to E_11 (its electron-electron part vanishes on triplets) and to terms that
  vanish on the energy shell, and are not part of this row.

  Reduction, in d = 3 with Pauli matrices: the spin-independent part is (1/4) Tr U_14; the spin-spin
  part is D^{ab} sigma1^a sigma2^b with D^{ab} = Tr(U_14 sigma1^a sigma2^b)/4; on a fine-structure
  centroid only its isotropic part (D^{aa}/3) sigma1.sigma2(3-vector) survives, which is
  (D^{aa}/6) sigma1.sigma2 in PYP21r's notation (sigma1.sigma2 = sigma1^{ij} sigma2^{ij} = 2 vec.vec).
  Single-spin terms are fine structure and are dropped. Both parts, times |q|^2, are matched exactly to
  the 21 quartic invariants of q, P1, P2 (P1 = p1 + q/2, P2 = p2 - q/2).
  The same reduction in d dimensions: the rotational average of sigma1^{ij} sigma2^{kl} is its
  projection on the only invariant, sigma1.sigma2 (delta^ik delta^jl - delta^il delta^jk) / (d (d - 1));
  the trace formula behind that coefficient is checked here with explicit Clifford matrices in
  d = 3, 4, 5. At d = 3 it is the D^aa/6 used for the value. H_14 has no 1/eps, so only d -> 3 enters
  its value; kappa is kept exact in eps in the output, the spin average is taken at d = 3.

Form factor: kappa from our stage D1 (d1_form_factors.json, exact in eps, alpha/pi units).
Units: m = 1, e^2 = 4 pi alpha; the result is alpha^2 times a momentum-space operator.

Output: helium/w5/d6_e14_output.txt and d6_e14.json (exact strings).
Run:  python helium/w5/d6_e14.py   (about 1.5 minutes)

This script compares nothing with the printed H_14; compare_d6b.py does that, after this output is pushed.
"""

import itertools
import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d6_e9_e11 as d6  # noqa: E402

ETA, KAP, EPS = d6.ETA, d6.KAP, d6.EPS


def kernel_e14_d3():
    """U_14 / e^2 as a 4 x 4 spin matrix (electron 1 (x) 2), d = 3, to eta^4 (the eta^4 part is E_14)."""
    gens = d6.clifford(3)
    d = 3
    P1, P2, q = d6.vec("P1_", d), d6.vec("P2_", d), d6.vec("q", d)
    p1 = [P1[k] - q[k] / 2 for k in range(d)]
    p1f = [P1[k] + q[k] / 2 for k in range(d)]
    p2 = [P2[k] + q[k] / 2 for k in range(d)]
    p2f = [P2[k] - q[k] / 2 for k in range(d)]
    J1, T1 = d6.bilinears(gens, p1f, p1, 2)
    J2, T2 = d6.bilinears(gens, p2f, p2, 2)
    J1_2 = J1[0].applyfunc(lambda x: sp.expand(x).coeff(ETA, 2) * ETA ** 2)   # second-order part of J^0
    J2_2 = J2[0].applyfunc(lambda x: sp.expand(x).coeff(ETA, 2) * ETA ** 2)
    T1_2 = T1[0].applyfunc(lambda x: sp.expand(x).coeff(ETA, 2) * ETA ** 2)   # T^0 starts at second order
    T2_2 = T2[0].applyfunc(lambda x: sp.expand(x).coeff(ETA, 2) * ETA ** 2)
    assert T1[0].applyfunc(lambda x: sp.expand(x).coeff(ETA, 0)) == sp.zeros(2)
    num = (-KAP / 4) * (d6.kron(T1_2, J2_2) + d6.kron(J1_2, T2_2))
    num = num.applyfunc(lambda x: sp.expand(x).coeff(ETA, 4))   # all of it is fourth order
    return num, (P1, P2, q)


def quartic_basis(P1, P2, q):
    dot = lambda a, b: sum(a[k] * b[k] for k in range(3))  # noqa: E731
    vecs = {"q": q, "P1": P1, "P2": P2}
    names = ["q", "P1", "P2"]
    pairs = [(a, b) for i, a in enumerate(names) for b in names[i:]]
    dots = {f"({a}.{b})": dot(vecs[a], vecs[b]) for a, b in pairs}
    keys = list(dots)
    basis = {}
    for i, k1 in enumerate(keys):
        for k2 in keys[i:]:
            basis[f"{k1}{k2}"] = sp.expand(dots[k1] * dots[k2])
    return basis


def match(expr, basis, variables):
    cs = sp.symbols(f"c0:{len(basis)}")
    trial = sum(c * b for c, b in zip(cs, basis.values()))
    eqs = sp.Poly(sp.expand(expr - trial), *variables).coeffs()
    sol = sp.solve(eqs, cs, dict=True)
    if len(sol) != 1:
        return None
    s = sol[0]
    out = {}
    for c, name in zip(cs, basis):
        v = sp.simplify(s.get(c, c))
        if v.free_symbols & set(cs):
            return None    # not unique
        if v != 0:
            out[name] = v
    return out


def isotropic_average_check(d):
    """Average over rotations of sigma1^{ij} sigma2^{kl} a^i b^j c^k e^l equals
    sigma1.sigma2 [(a.c)(b.e) - (a.e)(b.c)] / (d (d - 1)) as a spin matrix projected on its
    rotation-invariant part. Check: for explicit vectors, the trace of the product with
    sigma1.sigma2 (the invariant) agrees, since Tr[(sigma1^{ij} sigma2^{kl}) (sigma1.sigma2)] =
    2 n^2 (delta^ik delta^jl - delta^il delta^jk) (n the size of the sigma matrices)."""
    gens = d6.clifford(d)
    n = gens[0].shape[0]
    s1s2 = sp.zeros(n * n)
    for i in range(d):
        for j in range(d):
            if i != j:
                s1s2 += d6.kron(d6.sig2(gens, i, j), d6.sig2(gens, i, j))
    ok = True
    norm = (s1s2 * s1s2).trace()     # Tr (sigma1.sigma2)^2 = 2 n^2 d (d - 1)
    ok &= sp.simplify(norm - 2 * n * n * d * (d - 1)) == 0
    for (i, j, k, l) in itertools.product(range(d), repeat=4):
        if i == j or k == l:
            continue
        t = (d6.kron(d6.sig2(gens, i, j), d6.sig2(gens, k, l)) * s1s2).trace()
        expect = 2 * n * n * ((1 if (i == k and j == l) else 0) - (1 if (i == l and j == k) else 0))
        if sp.simplify(t - expect) != 0:
            ok = False
            break
    return bool(ok)


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D6, part 1b: E_14 (derived; the printed H_14 not used)")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("")
    checks = {}
    for d in (3, 4, 5):
        checks[f"bilinears_d{d}"] = d6.check_bilinears(d6.clifford(d))
        checks[f"isotropic_average_d{d}"] = isotropic_average_check(d)
    out(f"bilinears and the isotropic average of sigma1^ij sigma2^kl (d = 3, 4, 5): {checks}")

    num, (P1, P2, q) = kernel_e14_d3()
    SIG = d6.clifford(3)
    A = sp.expand(num.trace() / 4)
    Dab = [[sp.expand((num * d6.kron(SIG[a], SIG[b])).trace() / 4) for b in range(3)] for a in range(3)]
    Daa = sp.expand(sum(Dab[a][a] for a in range(3)))
    basis = quartic_basis(P1, P2, q)
    var = P1 + P2 + q
    si = match(A, basis, var)
    ss = match(Daa, basis, var)
    checks["spin_independent_matched"] = si is not None
    checks["spin_spin_trace_matched"] = ss is not None
    out("")
    out("1. U_14 / e^2 times |q|^2 (numerator), d = 3:")
    out(f"   spin-independent part: {si}")
    out(f"   isotropic spin-spin part D^aa (multiplies sigma1.sigma2(3-vector)/3): {ss}")
    out("")
    ff = d6.form_factors()
    kap = ff[KAP]
    e2 = 4 * sp.pi
    unit = 1 / sp.pi
    # e^2 kappa = 4 pi alpha (alpha/pi) kappa~ = 4 alpha^2 kappa~ (kappa appears linearly);
    # the isotropic spin part is (D^aa/3) vec.vec = (D^aa/6) sigma1.sigma2 (PYP21r's notation)
    res_si = {k: sp.factor(sp.cancel(e2 * unit * v.subs(KAP, kap))) for k, v in si.items()}
    res_ss = {k: sp.factor(sp.cancel(e2 * unit * v.subs(KAP, kap) / 6)) for k, v in ss.items()}
    out("2. H_14 (alpha^2 units; kappa from D1; spin part in PYP21r's sigma1.sigma2 = sigma1^ij sigma2^ij):")
    out("   H_14 = sum over terms: coefficient x invariant / |q|^2")
    for k, v in res_si.items():
        out(f"   spin-independent  {k} / q^2: exact {v}; eps -> 0: {sp.limit(v, EPS, 0)}")
    for k, v in res_ss.items():
        out(f"   sigma1.sigma2     {k} / q^2: exact {v}; eps -> 0: {sp.limit(v, EPS, 0)}")
    # the d-dimensional form of the spin part: average sigma1^{ij} sigma2^{kl} -> s1s2 (dd - dd)/(d(d-1));
    # in d = 3 that is the 1/6 used above. The kappa-linear coefficient is exact in eps; H_14 has no pole.
    all_ok = all(checks.values())
    out("")
    out(f"checks: {checks}")
    out(f"all checks pass: {all_ok}")
    res = {
        "stage": "D6 part 1b",
        "units": "alpha^2 times the momentum-space operator (m = 1, e^2 = 4 pi alpha); kappa in alpha/pi from d1_form_factors.json; d = 3 for the spin average",
        "numerator_over_e2_kappa_symbolic": {
            "spin_independent": {k: str(v) for k, v in si.items()},
            "Daa_spin_spin_trace": {k: str(v) for k, v in ss.items()},
        },
        "H14_over_q2": {
            "spin_independent": {k: str(v) for k, v in res_si.items()},
            "sigma1.sigma2": {k: str(v) for k, v in res_ss.items()},
        },
        "H14_over_q2_eps0": {
            "spin_independent": {k: str(sp.limit(v, EPS, 0)) for k, v in res_si.items()},
            "sigma1.sigma2": {k: str(sp.limit(v, EPS, 0)) for k, v in res_ss.items()},
        },
        "checks": checks,
        "all_checks_pass": bool(all_ok),
        "inputs": ["d1_form_factors.json (exact_in_eps)", "d6_e9_e11.py (spinors and bilinears)"],
        "notes": "Invariants are products of two of (q.q), (q.P1), (q.P2), (P1.P1), (P1.P2), (P2.P2); each term is divided by |q|^2. Single-spin terms dropped.",
    }
    (HERE / "d6_e14.json").write_text(json.dumps(res, indent=1) + "\n")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d6_e14_output.txt").write_text("\n".join(lines) + "\n")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
