#!/usr/bin/env python3
"""W5: the static part of PYP21r's delta H_1 at second order in two static fields, against our Dirac amplitude
(d2_onshell_coulomb2.json, stage D2 part 4, pushed in 9819da0 before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, eq. trafo3 (lines 287-304). Transcribed by hand
(m = 1; V = e A^0, so e E = -grad V; static fields: B = 0, d_t E = 0, pi = p):
    p^2/2 + e A^0                                               lines 287-288
    -p^4/8                                                      line 290
    -(e/8)(1 + 2 kappa)[div E + sigma^{ij} {E^i, pi^j}]           lines 291-292
    +p^6/16                                                     line 297
    +(kappa^2 + kappa + 1) e^2 E^2 / 8                          line 298
    +((3 + 4 kappa)/64) e {p^2, div E + sigma^{ij} {E^i, p^j}}    lines 300-301
    +(5 i e/128) [p^2, {p, E}]                                  line 302
The magnetic terms (lines 289, 295-296) and -(e kappa/16){pi^k, d_t E^k + d^i B^{ik}} (lines 303-304)
vanish for static fields. The "..." at the end of line 304 is not known; the check below says whether
anything it might hide is needed here.

Momentum space, for a field V = e^{i q.x} between <p'| and |p> (q = p' - p): e E -> -i q,
e div E -> q^2, sigma^{ij}{e E^i, p^j} -> -i sigma.(q x (p + p')) (sigma^{ij} = epsilon^{ijk} sigma^k),
{p^2, X} -> (p'^2 + p^2) X, [p^2, {p, e E}] -> -i (p'^2 - p^2)(p + p').q. With two fields, the cross term
of e^2 E^2 is 2 grad V_1 . grad V_2 -> -2 q_1.q_2.

The check: on the energy shell (|p'| = |p|),
    T2_FW = C + sum over the two orders W(p', k) W(k, p) / (E_p - E_k),
with W the printed one-field static vertex, E_p the printed kinetic energy (p^2/2 - p^4/8 + p^6/16) and C the
printed contact -(kappa^2 + kappa + 1) q_1.q_2 / 4, must equal T2_D (our Dirac amplitude) through eta^2.

Rows:
  A. the printed one-field static vertex on the energy shell equals the Dirac one (d2_onshell_coulomb2.U)
     through eta^4: spin-independent part and spin part;
  B. per order of absorption, the numerator difference N_D - N_FW is divisible by p^2 - k^2 (no pole is
     left), through eta^4;
  C. T2_D - T2_FW = 0 at eta^-2, eta^-1, eta^0, eta^1 and eta^2; at eta^2 by powers of kappa (kappa^0,
     kappa^1, kappa^2).
Negative controls: without the off-shell term of line 302, and with the E^2 coefficient's kappa term
changed, row C at eta^2 fails.

  python helium/w5/compare_d2d.py [--sources DIR] > helium/w5/compare_d2d_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d2_onshell_coulomb2 as dd  # noqa: E402

ETA, KAP = dd.ETA, dd.KAP
I = sp.I
R = sp.Rational
GENS = dd.GENS

FRAGMENTS = [
    ("pi^2/2", 287, r"\delta H_1 = &\ \frac{\vec \pi^{2}}{2\,m}  +"),
    ("e A^0", 288, r"e A^0 -"),
    ("pi^4", 290, r"-\frac{\vec \pi^{\;4}}{8\,m^3}"),
    ("spin-orbit a", 291, r"-\frac{e}{8\,m^2}\,(1+2\,\kappa)\,"),
    ("spin-orbit b", 292, r"\left[\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E^i,\pi^j\}\right]"),
    ("p^6", 297, r"+\frac{\vec{p}^{\,6}}{16\,m^5}"),
    ("E^2", 298, r"+\frac{(\kappa^2+\kappa+1)}{8\,m^3}\,e^2\,\vec E^2"),
    ("1/m^4 a", 300, r"+\frac{3+4\,\kappa}{64\,m^4}e\,"),
    ("1/m^4 b", 301, r"\bigl\{\vec p^{\;2},\,\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E^i,p^j\}\bigr\}"),
    ("1/m^4 c", 302, r"+ \frac{5\,{\rm i}\,e}{128 m^4}\,[p^2, \{\vec{p}\,,\,\vec{E}\}  ]"),
    ("time derivative a", 303, r"- \frac{e\,\kappa}{16 m^3} \,"),
    ("time derivative b", 304, r"\{\pi^k, \partial_{t}E^k + \nabla^i\,B^{ik}\} + \ldots,\\"),
]


def check_sources(src):
    """Return the list of fragments not found on their cited lines (empty if all are)."""
    path = Path(src) / "pyp21r" / "hela7rad_corrected2.tex"      # the layout of W5_SOURCES the other tests use
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    bad = []
    for name, ln, frag in FRAGMENTS:
        if frag not in lines[ln - 1]:
            bad.append((name, ln))
    return bad


def dot(a, b):
    return sp.expand(sum(x * y for x, y in zip(a, b)))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def sigma_dot(v):
    return sum((v[k] * GENS[k] for k in range(3)), sp.zeros(2))


def W(pf, pi, off_shell_term=True):
    """The printed one-field static vertex <pf| ... |pi> for V = e^{i q.x}, q = pf - pi; eta-scaled."""
    q = [pf[j] - pi[j] for j in range(3)]
    s = [pi[j] + pf[j] for j in range(3)]
    so = (dot(q, q) * sp.eye(2) - I * sigma_dot(cross(q, s))) * ETA ** 2        # div E + sigma{E, p}
    pp = (dot(pf, pf) + dot(pi, pi)) * ETA ** 2
    M = sp.eye(2) - R(1, 8) * (1 + 2 * KAP) * so + R(3, 64) * (1 + R(4, 3) * KAP) * pp * so
    if off_shell_term:
        M += R(5, 128) * (dot(pf, pf) - dot(pi, pi)) * dot(s, q) * ETA ** 4 * sp.eye(2)
    return M.applyfunc(sp.expand)


def inv_F(p, k):
    """(p^2 - k^2)/(E_p - E_k) through eta^4, with the printed kinetic energy p^2/2 - p^4/8 + p^6/16."""
    a, b = dot(p, p) * ETA ** 2, dot(k, k) * ETA ** 2
    F = R(1, 2) - (a + b) / 8 + (a * a + a * b + b * b) / 16      # (E_p - E_k)/(p^2 - k^2), exact here
    x = sp.expand(1 - 2 * F)
    return dd.trunc_scalar(2 * (1 + x + x * x), 4)


def load_dirac():
    data = json.loads((HERE / "d2_onshell_coulomb2.json").read_text())
    loc = {str(s): s for s in (dd.P1, dd.P2, dd.Q3, dd.A1, dd.A2, dd.A3, KAP)}
    out = {}
    for name, rec in data["orders"].items():
        comps = {int(n): [sp.sympify(x, locals=loc) for x in v] for n, v in rec["N_D"].items()}
        out[name] = (sp.sympify(rec["D_over_eta2"], locals=loc), comps)
    return data, out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    ap.add_argument("--outdir", default=str(HERE), help="where compare_d2d.json goes (tests use a temporary one)")
    args = ap.parse_args(argv)
    rows = []

    def row(name, ok):
        rows.append((name, bool(ok)))
        print(f"  [{'equal' if ok else 'DIFFERENT'}] {name}")

    print("W5: static delta H_1 (PYP21r eq. trafo3) at second order in two static fields, against our Dirac T2")
    print(f"python {sys.version.split()[0]}, sympy {sp.__version__}; input d2_onshell_coulomb2.json (9819da0)")
    print()
    data, dirac = load_dirac()
    p, pf, q1, q2 = dd.kinematics()

    # A. one-field vertex on the energy shell, through eta^4
    print("A. printed one-field static vertex on the energy shell (|p'| = |p|) against the Dirac U, through eta^4")
    Wd = W(pf, p)
    Ud = dd.U(pf, p)
    cw, cu = dd.pauli_components(Wd), dd.pauli_components(Ud)
    for n in (2, 4):
        row(f"spin-independent part at eta^{n}", sp.expand(cw[0].coeff(ETA, n) - cu[0].coeff(ETA, n)) == 0)
        row(f"spin part at eta^{n}", all(sp.expand(cw[k].coeff(ETA, n) - cu[k].coeff(ETA, n)) == 0 for k in (1, 2, 3)))
    print()

    def t2_difference(off_shell_term=True, contact_kappa_coeff=1):
        """Sum over orders of (N_D - N_FW)/D per eta order, minus the printed contact; and divisibility."""
        E2 = -(KAP ** 2 + contact_kappa_coeff * KAP + 1) * dot(q1, q2) / 4      # printed contact at eta^2
        diffs = {n: [0, 0, 0, 0] for n in range(-2, 3)}
        divisible = {}
        for name, qa, qb in (("12", q1, q2), ("21", q2, q1)):
            D, ND = dirac[name]
            k = [p[j] + qa[j] for j in range(3)]
            NFW = (W(pf, k, off_shell_term) * W(k, p, off_shell_term)).applyfunc(sp.expand)
            NFW = (NFW * inv_F(p, k)).applyfunc(lambda x: dd.trunc_scalar(x, 4))
            cf = dd.pauli_components(NFW)
            ok_div = True
            for m in range(5):
                for c in range(4):
                    delta = sp.expand(ND[m][c] - cf[c].coeff(ETA, m))
                    if delta == 0:
                        continue
                    gens = (dd.P1, dd.P2, dd.Q3, dd.A1, dd.A2, dd.A3, KAP)
                    quo, rem = sp.div(sp.Poly(delta, *gens), sp.Poly(D, *gens))
                    if not rem.is_zero:
                        ok_div = False
                    diffs[m - 2][c] += quo.as_expr()
            divisible[name] = ok_div
        diffs[2][0] -= E2
        return diffs, divisible

    print("B. per order of absorption, N_D - N_FW divisible by p^2 - k^2 through eta^4 (no pole left)")
    diffs, divisible = t2_difference()
    for name, ok in divisible.items():
        row(f"order {name} (q{name[0]} absorbed first)", ok)
    print()
    print("C. T2_D - T2_FW with the printed contact (kappa^2 + kappa + 1) e^2 E^2 / 8")
    for n in range(-2, 3):
        vals = [sp.expand(x) for x in diffs[n]]
        if n < 2:
            row(f"eta^{n}: zero", all(v == 0 for v in vals))
        else:
            for kp in range(3):
                row(f"eta^2, kappa^{kp} part: zero", all(sp.expand(v).coeff(KAP, kp) == 0 for v in vals))
            row("eta^2: no kappa^3 or higher term", all(sp.Poly(v, KAP).degree() <= 2 if v != 0 else True for v in vals))
    resid = {f"eta^{n}": [str(sp.factor(sp.expand(x))) for x in diffs[n]] for n in range(-2, 3)}
    print()

    print("Negative controls (must differ):")
    d_off, _ = t2_difference(off_shell_term=False)
    neg1 = any(sp.expand(x) != 0 for x in d_off[2])
    print(f"  without the off-shell term of line 302: eta^2 residual "
          f"{sp.factor(sp.expand(d_off[2][0]))} (1-part) -> {'differs [pass]' if neg1 else 'zero [FAIL]'}")
    d_k, _ = t2_difference(contact_kappa_coeff=2)
    neg2 = any(sp.expand(x) != 0 for x in d_k[2])
    print(f"  with (kappa + 1)^2 in place of kappa^2 + kappa + 1: eta^2 residual "
          f"{sp.factor(sp.expand(d_k[2][0]))} (1-part) -> {'differs [pass]' if neg2 else 'zero [FAIL]'}")
    print()
    # what the free-spinor version's contact Z (d2_onshell_coulomb2) is, for the record
    print(f"For the record: the contact in the free-spinor version of the one-field vertex (our Z) is "
          f"({data['contact_Z_eta2']['over_q1.q2']}) q1.q2; the printed version's is "
          f"(-(kappa^2 + kappa + 1)/4) q1.q2. They differ because the two versions' one-field vertices differ "
          f"off the energy shell; only the sum with the iteration is fixed.")
    print()

    src_bad = None
    if args.sources:
        src_bad = check_sources(args.sources)
        print(f"Source-line check: {len(FRAGMENTS) - len(src_bad)} of {len(FRAGMENTS)} cited fragments on their lines"
              + ("" if not src_bad else f"; missing: {src_bad}"))
    n_eq = sum(ok for _, ok in rows)
    print(f"Rows: {n_eq} of {len(rows)} equal. Negative controls: {int(neg1) + int(neg2)} of 2 differ as they must.")
    res = {
        "rows": [[nm, ok] for nm, ok in rows],
        "negative_controls": {"without_line_302_term_differs": neg1, "kappa_coefficient_2_differs": neg2},
        "residual_T2D_minus_T2FW": resid,
        "source_fragments_missing": src_bad,
        "source": "arXiv:2012.00503v2 hela7rad_corrected2.tex eq. trafo3, lines 287-304",
    }
    (Path(args.outdir) / "compare_d2d.json").write_text(json.dumps(res, indent=1) + "\n")
    return res


if __name__ == "__main__":
    main()
