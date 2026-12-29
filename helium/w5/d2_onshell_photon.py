"""W5 stage D2, part 3: the on-shell one-transverse-photon amplitude of a free electron with the Pauli term,
from Dirac spinors, through third order in the momenta.

Task W5 (helium/TASKS.md); NOTES.md section 21e item 2 asked for it, section 22h records it. It is the
input of a check (compare_d2c.py, written after this output is pushed) of the one-photon vertices of
PYP21r's delta H_1 (arXiv:2012.00503v2, eq. trafo3) that D6 parts 2 and 4 took as printed: on the energy
shell the first-order matrix element of a Foldy-Wouthuysen Hamiltonian between free states is the same in
every version of the transformation (the generator's part i S (E - E' + omega) vanishes there), so it
must equal the Dirac matrix element.

What is computed (exact, SymPy; m = 1; e the electron charge):
  * an external transverse field A^mu = (0, eps e^{i q.x - i omega t}), eps.q = 0, absorbed by an electron
    p -> p' = p + q, with omega = E(p') - E(p) (the energy shell), E(p) = sqrt(1 + p^2);
  * the vertex Gamma^mu = gamma^mu + (i kappa/2) sigma^{mu nu} q_nu (F_1 = 1, F_2 = kappa; the slopes
    belong to delta H_2 and are left out), sigma^{mu nu} = (i/2)[gamma^mu, gamma^nu], q_nu = (omega, -q);
  * the matrix element M = e ubar(p') Gamma^mu u(p) A_mu = -e ubar(p') Gamma^i u(p) eps^i, with u(p) the
    free spinors normalized to u^dagger u = 1 (d6_e9_e11.spinor), which the free FW transformation maps to
    the Pauli spinors;
  * expanded in a bookkeeping eta (p, p', q ~ eta, omega ~ eta^2) through eta^3, in d = 3 (Pauli matrices)
    and d = 4 (4 x 4 Clifford generators); the even orders vanish (checked).
The result is stored per order as M/e = a0 + sum_{i<j} a_ij sigma^{ij} (sigma^{ij} = [sigma^i, sigma^j]/(2i)),
with the a's polynomials in p, q, eps, kappa; eps.q = 0 is not imposed here, and omega is replaced by its
expansion.

Checks without the paper: the Clifford algebra and u^dagger u = 1 (d6_e9_e11); the eta^1 part is the
textbook Pauli coupling -(1/2)(p' + p).eps - (i/2)(1 + kappa) sigma^{ij} q^i eps^j (for eps.q = 0), i.e.
g = 2(1 + kappa); the decomposition reproduces the matrix; current conservation q_mu ubar Gamma^mu u = 0
on the energy shell, through eta^3.

Output: helium/w5/d2_onshell_photon.json and _output.txt.
Run: python helium/w5/d2_onshell_photon.py   (about 25 s for d = 3, 2.5 minutes with d = 4, beside other jobs)
This script compares nothing with the paper.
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

ETA = d6.ETA
KAP = d6.KAP
I = sp.I
ORDER = 3


def omega_series(p, pf):
    s, sf = sum(x * x for x in p), sum(x * x for x in pf)
    e = lambda t: sp.series(sp.sqrt(1 + ETA ** 2 * t), ETA, 0, ORDER + 2).removeO()  # noqa: E731
    return sp.expand(e(sf) - e(s))


def amplitude(d):
    gens = d6.clifford(d)
    g0, gs = d6.dirac(gens)
    p = d6.vec("p", d)
    q = d6.vec("q", d)
    eps = d6.vec("e", d)
    pf = [p[k] + q[k] for k in range(d)]
    ui, uf = d6.spinor(gens, p), d6.spinor(gens, pf)
    w = omega_series(p, pf)
    N = g0.shape[0]
    comm = lambda a, b: a * b - b * a  # noqa: E731
    tr = lambda X: d6.trunc(X, ORDER)  # noqa: E731
    left = tr(uf.H * g0)                     # truncating every product at eta^3 is exact through eta^3
    sand = lambda G: tr(tr(left * G) * ui)   # noqa: E731
    M = sp.zeros(gens[0].shape[0])
    gam_bar = {}
    for i in range(d):
        # Gamma^i = gamma^i + (i kappa/2) sigma^{i nu} q_nu = gamma^i - (kappa/4)([g^i, g^0] w - [g^i, g^j] q^j)
        G = gs[i] - (KAP / 4) * (comm(gs[i], g0) * w - sum((comm(gs[i], gs[j]) * ETA * q[j] for j in range(d)), sp.zeros(N)))
        gam_bar[i] = sand(G.applyfunc(sp.expand))
        M += -eps[i] * gam_bar[i]
    M = tr(M)
    # current conservation: q_mu Gamma^mu = w Gamma^0 - q^j Gamma^j between the spinors
    G0 = g0 + (KAP / 4) * sum((comm(g0, gs[j]) * ETA * q[j] for j in range(d)), sp.zeros(N))
    cons = tr(w * sand(G0.applyfunc(sp.expand)))
    for j in range(d):
        cons -= tr(ETA * q[j] * gam_bar[j])
    cons = tr(cons)
    return gens, p, q, eps, M, cons


def decompose(gens, M):
    """M = a0 + sum_{i<j} a_ij sigma^{ij}: coefficients by traces (the sigma^{ij} are orthogonal)."""
    n = gens[0].shape[0]
    d = len(gens)
    a0 = sp.expand(M.trace() / n)
    coeffs = {"1": a0}
    recon = a0 * sp.eye(n)
    for i, j in itertools.combinations(range(d), 2):
        s = d6.sig2(gens, i, j)
        c = sp.expand((s * M).trace() / (s * s).trace())
        coeffs[f"s{i}{j}"] = c
        recon += c * s
    ok = sp.expand(recon - M) == sp.zeros(n)
    return coeffs, ok


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D2, part 3: on-shell one-photon amplitude from Dirac spinors with the Pauli term (no paper input)")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    checks, store = {}, {}
    for d in (3, 4):
        gens, p, q, eps, M, cons = amplitude(d)
        coeffs, ok = decompose(gens, M)
        checks[f"decomposition_reproduces_M_d{d}"] = ok
        checks[f"current_conservation_d{d}"] = all(sp.expand(x) == 0 for x in cons)
        by_order = {}
        for key, c in coeffs.items():
            for k in range(ORDER + 1):
                ck = sp.expand(c).coeff(ETA, k)
                if k % 2 == 0:
                    checks[f"even_order_{k}_vanishes_{key}_d{d}"] = ck == 0
                elif ck != 0:
                    by_order.setdefault(str(k), {})[key] = str(ck)
        # textbook eta^1 part, for eps.q = 0: -(1/2)(2p + q).eps - (i/2)(1 + kappa) sigma^{ij} q^i eps^j
        sub = {eps[d - 1]: -sum(eps[k] * q[k] for k in range(d - 1)) / q[d - 1]}
        pauli = {"1": -sum((2 * p[k] + q[k]) * eps[k] for k in range(d)) / 2}
        for i, j in itertools.combinations(range(d), 2):
            pauli[f"s{i}{j}"] = -(I / 2) * (1 + KAP) * (q[i] * eps[j] - q[j] * eps[i])
        ok1 = all(sp.simplify((sp.sympify(by_order["1"].get(k_, "0"), locals={str(s): s for s in p + q + eps + [KAP]})
                               - v).subs(sub)) == 0 for k_, v in pauli.items())
        checks[f"eta1_is_pauli_coupling_g_2(1+kappa)_d{d}"] = ok1
        store[str(d)] = by_order
        out(f"d = {d}: orders {sorted(by_order)}; {sum(len(v) for v in by_order.values())} coefficients "
            f"({time.time() - t0:.0f} s)")
    out("")
    for k in ("1", "3"):
        out(f"eta^{k}, d = 3:")
        for key, v in store["3"][k].items():
            out(f"   {key}: {v}")
    all_ok = all(checks.values())
    out("")
    out(f"checks: {checks}")
    out(f"all checks pass: {all_ok}")
    js = {"stage": "D2 part 3",
          "form": "M/e = a0 + sum_{i<j} a_ij sigma^{ij} per order of eta; p in, p + q out; eps the polarization "
                  "(eps.q = 0 not imposed); omega = E(p+q) - E(p) expanded; symbols p0.., q0.., e0.., kappa",
          "coefficients": store, "checks": {k: bool(v) for k, v in checks.items()}, "all_checks_pass": bool(all_ok)}
    (HERE / "d2_onshell_photon.json").write_text(json.dumps(js, indent=1) + "\n")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d2_onshell_photon_output.txt").write_text("\n".join(lines) + "\n")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
