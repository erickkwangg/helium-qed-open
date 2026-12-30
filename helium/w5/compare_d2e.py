#!/usr/bin/env python3
"""W5: PYP21r's delta H_1 at second order in one static field and one transverse photon, the seagull term
included, against our Dirac amplitude (d2_onshell_seagull.json, stage D2 part 5, pushed in 5d1560c before
this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, eq. trafo3 (lines 287-304), as transcribed in
compare_d2c.py (the one-photon terms through 1/m^3, with the Hermitian reading of the term
4 kappa p^k sigma^{ki} B^{ij} p^j of line 296, which stage D2 part 3 found to be the one the Dirac theory
gives) and compare_d2d.py (the static terms). The two-field term checked here comes from the spin-orbit
term of lines 291-292 with pi = p - e A:
    -(e/8)(1 + 2 kappa) sigma^{ij} {E^i, pi^j}  ->  +(e^2/4)(1 + 2 kappa) sigma^{ij} E^i A^j,
which for e E = -grad V, V = e^{i q.x}, and e A = eps is C = -(i/4)(1 + 2 kappa) sigma.(q x eps). No other
term of eq. trafo3 couples one static field and one transverse photon below 1/m^3 (the E^2 cross term
2 E_static.E_photon starts two orders higher).

The check: on the energy shell, T2_FW = C + sum over the two orders W_b(p', k) W_a(k, p)/(E_int - E_k), with
the printed one-field vertices W, the printed kinetic energy (p^2/2 - p^4/8 + p^6/16) and the photon
frequency omega = E(p') - E(p), must equal T2_D through eta^1 (relative order eta^2).

Rows: A, per order of absorption, N_D - N_FW divisible by the denominator (no pole left); B,
T2_D - T2_FW = 0 at eta^-1, eta^0 and eta^1 (at eta^1 by powers of kappa).
Negative controls: (1 + kappa) in place of (1 + 2 kappa) in C; C left out; the literal reading of the
line-296 term.

  python helium/w5/compare_d2e.py [--sources DIR] [--outdir DIR] > helium/w5/compare_d2e_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d2_onshell_coulomb2 as c2  # noqa: E402
import d2_onshell_seagull as sg  # noqa: E402
import compare_d2c  # noqa: E402
import compare_d2d  # noqa: E402

ETA, KAP, I, R = c2.ETA, c2.KAP, sp.I, sp.Rational
GENS = c2.GENS
SIG = {(i, j): (GENS[i] * GENS[j] - GENS[j] * GENS[i]) / (2 * I) for i in range(3) for j in range(3)}
GEN_SYMS = (sg.P1, sg.P2, sg.P3, sg.A1, sg.A2, sg.A3, sg.K3, sg.E1, sg.E2, KAP)


def dot(a, b):
    return sp.expand(sum(x * y for x, y in zip(a, b)))


def W_photon(pf, pi, kv, eps, w, hermitian=True):
    """The printed one-photon vertex <pf| ... |pi> through eta^3 (compare_d2c's transcription), off the shell:
    kv the photon momentum, w its frequency (series), eta-scaled momenta."""
    pf_, pi_ = [ETA * x for x in pf], [ETA * x for x in pi]
    k_ = [ETA * x for x in kv]
    one = sp.eye(2)
    B = lambda i, j: I * (k_[i] * eps[j] - k_[j] * eps[i])  # noqa: E731
    sB = sum((SIG[i, j] * B(i, j) for i in range(3) for j in range(3)), sp.zeros(2))
    s = [pi_[j] + pf_[j] for j in range(3)]
    M = -dot(s, eps) / 2 * one - (1 + KAP) / 4 * sB
    M += R(1, 8) * (dot(pf_, pf_) + dot(pi_, pi_)) * dot(s, eps) * one
    M += -(1 + 2 * KAP) / 8 * sum((SIG[i, j] * I * w * eps[i] * s[j] for i in range(3) for j in range(3)), sp.zeros(2))
    M += R(1, 16) * ((1 + KAP / 2) * (dot(pf_, pf_) + dot(pi_, pi_)) * sB + KAP * dot(pf_, pi_) * sB)
    M += -(KAP / 16) * dot(s, eps) * (-dot(k_, k_)) * one          # (omega^2 - k^2) -> -k^2 through eta^3
    if hermitian:
        pB = sum((SIG[k, i] * B(i, j) * (pf_[k] * pi_[j] + pf_[j] * pi_[k]) / 2 for i in range(3) for j in range(3)
                  for k in range(3)), sp.zeros(2))
    else:
        pB = sum((SIG[k, i] * pf_[k] * B(i, j) * pi_[j] for i in range(3) for j in range(3) for k in range(3)), sp.zeros(2))
    M += R(1, 16) * 4 * KAP * pB
    return M.applyfunc(lambda x: c2.trunc_scalar(x, 3))


def load_dirac():
    data = json.loads((HERE / "d2_onshell_seagull.json").read_text())
    loc = {str(s): s for s in GEN_SYMS}
    out = {}
    for name, rec in data["orders"].items():
        comps = {int(n): [sp.sympify(x, locals=loc) for x in v] for n, v in rec["N_D"].items()}
        out[name] = (sp.sympify(rec["D_over_eta2"], locals=loc), comps)
    return data, out


def t2_difference(dirac, seagull_coeff=2, with_seagull=True, hermitian=True):
    p, pf, q, k, eps = sg.kinematics()
    w = sg.omega(p, pf)
    qxe = [q[1] * eps[2] - q[2] * eps[1], q[2] * eps[0] - q[0] * eps[2], q[0] * eps[1] - q[1] * eps[0]]
    C = [0] + [-(I / 4) * (1 + seagull_coeff * KAP) * qxe[j] for j in range(3)] if with_seagull else [0, 0, 0, 0]
    diffs = {n: [0, 0, 0, 0] for n in (-1, 0, 1)}
    divisible = {}
    for name in ("C_first", "g_first"):
        D, ND = dirac[name]
        if name == "C_first":
            kint = [p[j] + q[j] for j in range(3)]
            N = W_photon(pf, kint, k, eps, w, hermitian) * compare_d2d.W(kint, p)
            invF = compare_d2d.inv_F(p, kint)
        else:
            kint = [p[j] + k[j] for j in range(3)]
            N = compare_d2d.W(pf, kint) * W_photon(kint, p, k, eps, w, hermitian)
            invF = compare_d2d.inv_F(pf, kint)
        N = (N.applyfunc(sp.expand) * invF).applyfunc(lambda x: c2.trunc_scalar(x, 3))
        cf = c2.pauli_components(N)
        ok = True
        for m in range(1, 4):
            for c in range(4):
                delta = sp.expand(ND[m][c] - cf[c].coeff(ETA, m))
                if delta == 0:
                    continue
                quo, rem = sp.div(sp.Poly(delta, *GEN_SYMS), sp.Poly(D, *GEN_SYMS))
                if not rem.is_zero:
                    ok = False
                diffs[m - 2][c] += quo.as_expr()
        divisible[name] = ok
    for c in range(4):
        diffs[1][c] -= C[c]
    return {n: [sp.expand(x) for x in v] for n, v in diffs.items()}, divisible


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    ap.add_argument("--outdir", default=str(HERE))
    args = ap.parse_args(argv)
    rows = []

    def row(name, ok):
        rows.append((name, bool(ok)))
        print(f"  [{'equal' if ok else 'DIFFERENT'}] {name}")

    print("W5: delta H_1 (PYP21r eq. trafo3) at second order in a static field and a transverse photon, the seagull")
    print("(e^2/4)(1 + 2 kappa) sigma^{ij} E^i A^j included, against our Dirac T2")
    print(f"python {sys.version.split()[0]}, sympy {sp.__version__}; input d2_onshell_seagull.json (5d1560c)")
    print()
    data, dirac = load_dirac()
    diffs, divisible = t2_difference(dirac)
    print("A. per order of absorption, N_D - N_FW divisible by the denominator through eta^3 (no pole left)")
    for name, ok in divisible.items():
        row(f"order {name}", ok)
    print()
    print("B. T2_D - T2_FW with the printed seagull")
    for n in (-1, 0):
        row(f"eta^{n}: zero", all(x == 0 for x in diffs[n]))
    for kp in range(2):
        row(f"eta^1, kappa^{kp} part: zero", all(x.coeff(KAP, kp) == 0 for x in diffs[1]))
    row("eta^1: no kappa^2 or higher term", all(sp.Poly(x, KAP).degree() <= 1 if x != 0 else True for x in diffs[1]))
    print()
    print("Negative controls (must differ):")
    nd1, _ = t2_difference(dirac, seagull_coeff=1)
    neg1 = any(x != 0 for x in nd1[1])
    print(f"  (1 + kappa) in place of (1 + 2 kappa): eta^1 residual sigma_z part {sp.factor(nd1[1][3])} -> "
          f"{'differs [pass]' if neg1 else 'zero [FAIL]'}")
    nd2, _ = t2_difference(dirac, with_seagull=False)
    neg2 = any(x != 0 for x in nd2[1])
    print(f"  seagull left out: eta^1 residual sigma_z part {sp.factor(nd2[1][3])} -> {'differs [pass]' if neg2 else 'zero [FAIL]'}")
    nd3, div3 = t2_difference(dirac, hermitian=False)
    neg3 = (not all(div3.values())) or any(x != 0 for v in nd3.values() for x in v)
    print(f"  literal reading of the line-296 term: divisible {div3} -> {'differs [pass]' if neg3 else 'same [FAIL]'}")
    print()
    print(f"For the record: our free-spinor contact Z is ({data['contact_Z_eta1_over_sigma.(q x eps)']}) sigma.(q x eps); the "
          f"printed seagull is (-I*(2*kappa + 1)/4) sigma.(q x eps). As for E^2 (compare_d2d), the two versions' one-field "
          f"vertices differ off the energy shell; only the sum with the iteration is fixed.")
    print()
    src_bad = None
    if args.sources:
        src_bad = compare_d2c.check_sources(args.sources) + compare_d2d.check_sources(args.sources)
        n_frag = len(compare_d2c.FRAGMENTS) + len(compare_d2d.FRAGMENTS)
        print(f"Source-line check: {n_frag - len(src_bad)} of {n_frag} cited fragments on their lines"
              + ("" if not src_bad else f"; missing: {src_bad}"))
    n_eq = sum(ok for _, ok in rows)
    print(f"Rows: {n_eq} of {len(rows)} equal. Negative controls: {int(neg1) + int(neg2) + int(neg3)} of 3 differ as they must.")
    res = {
        "rows": [[nm, ok] for nm, ok in rows],
        "negative_controls": {"seagull_1_plus_kappa_differs": neg1, "no_seagull_differs": neg2,
                              "literal_line_296_differs": neg3},
        "residual_T2D_minus_T2FW": {f"eta^{n}": [str(sp.factor(x)) for x in v] for n, v in diffs.items()},
        "source_fragments_missing": src_bad,
        "source": "arXiv:2012.00503v2 hela7rad_corrected2.tex eq. trafo3, lines 287-304",
    }
    (Path(args.outdir) / "compare_d2e.json").write_text(json.dumps(res, indent=1) + "\n")
    return res


if __name__ == "__main__":
    main()
