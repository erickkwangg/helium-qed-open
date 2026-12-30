"""W5 stage D10, part 2: E_9, the one Feynman-gauge row of E_SE's high-energy part, in Coulomb gauge.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D10; A2's row SE8, the
"gauge switch": PYP21r computes E_9, the one-photon exchange between the electrons with one
vertex carrying the form-factor slopes, in Feynman gauge, and the rest of E_H in Coulomb gauge).
Stage D6 part 1 (d6_e9_e11.py) derived E_9's kernel in Feynman gauge, in d = 3, 4 and 5 with
explicit Clifford matrices. This script forms the same exchange in Coulomb gauge, in d = 3 and 4
(d = 5 would take over 15 minutes here), and compares the two kernels with each other (internal;
no printed coefficient is used or compared).

Method (exact, SymPy), with d6_e9_e11.py's functions unchanged (Clifford matrices, spinors,
bilinears J^mu and T^mu = ubar q^j [gamma^j, gamma^mu] u, its kernel and its symbols F1p, F1pp, F2p):

  - The slope vertex is t times a current: F1(t) - 1 = F1p t + (F1pp/2) t^2 multiplies gamma^mu and
    F2(t) - kappa = F2p t multiplies the Pauli term. In Feynman gauge the t cancels the propagator
    -g/t (d6's kernel). In Coulomb gauge t D^C has 00: -(1 - q0^2/|q|^2), 0i: 0,
    ij: -(delta_ij - q_i q_j/|q|^2) (stage D10 part 1, d10_vp_gauge.py, derived the same form from
    the matrices). So Coulomb minus Feynman is the slope current contracted with
    Delta S: 00: -q0^2/|q|^2, ij: +q_i q_j/|q|^2, for both diagrams (slopes on electron 1, or on 2).
  - q0 is written with the on-shell energies, as in part 1: q01 = E(p1') - E(p1), q02 = E(p2) - E(p2');
    prescriptions (a) q0 = q01, (b) q0 = q02, (c) q0^2 = q01 q02, (d) q0 = (q01 + q02)/2.
  - Checked in each d: the difference has no eta^0 or eta^1 part; at eta^2 it is spin-independent;
    for (c) it is 0 identically; for (a), (b), (d) it vanishes on the energy shell, which at this
    order is (P1 - P2).q = 0 (P1 = p1 + q/2, P2 = p2 - q/2, d6's variables); the Pauli-term current
    drops out (q.T = 0 identically); and the difference is -2 F1p (omega1 omega2 - q0^2)/|q|^2 with
    omega1 = P1.q, omega2 = P2.q (both diagrams, J^0 -> 1).
  - So in Coulomb gauge with (c), E_9's kernel equals d6's Feynman-gauge kernel identically, in
    d = 3 and 4, and its coefficients a0, a1, a2, c (and H_9) are unchanged. Only Clifford
    relations enter, as in d6, so the same is expected in every d (not run here for d = 5).

Negative control: the Coulomb line's q0^2 term kept but the transverse q_i q_j/|q|^2 term left out
gives a difference that does not vanish on the energy shell.

What this does not settle (NOTES 29g): the bound-state representation of the Coulomb line's q0^2.
With (a), (b) or (d) the difference is F1p times a nonlocal operator times the off-shellness, and
F1p carries the 1/eps pole of the slope (stage D1).

Output: helium/w5/d10_e9_gauge.json and d10_e9_gauge_output.txt.
Run: python helium/w5/d10_e9_gauge.py   (about 4 minutes; d = 4 is the slow part)
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import d6_e9_e11 as d6  # noqa: E402

ETA = d6.ETA
F1p, F1pp, F2p = d6.F1p, d6.F1pp, d6.F2p
CHECKS = []
DIMS = (3, 4)


def check(name, ok):
    CHECKS.append((name, bool(ok)))
    if not ok:
        raise AssertionError(f"check failed: {name}")


def energy(p, order=4):
    return sp.expand(sp.series(sp.sqrt(1 + ETA ** 2 * sum(c ** 2 for c in p)), ETA, 0, order + 1).removeO())


def cut(x, order):
    x = sp.expand(x)
    return sp.Add(*[x.coeff(ETA, k) * ETA ** k for k in range(order + 1)])


def q0sq(q01, q02, pres):
    v = {"a": q01 ** 2, "b": q02 ** 2, "c": q01 * q02, "d": ((q01 + q02) / 2) ** 2}[pres]
    return cut(v, 4)


_CACHE = {}


def pieces(d):
    """d6's bilinears for both electrons in d6's variables (cached per d)."""
    if d not in _CACHE:
        gens = d6.clifford(d)
        P1, P2, q = d6.vec("P1_", d), d6.vec("P2_", d), d6.vec("q", d)
        p1 = [P1[k] - q[k] / 2 for k in range(d)]
        p1f = [P1[k] + q[k] / 2 for k in range(d)]
        p2 = [P2[k] + q[k] / 2 for k in range(d)]
        p2f = [P2[k] - q[k] / 2 for k in range(d)]
        J1, T1 = d6.bilinears(gens, p1f, p1, 2)
        J2, T2 = d6.bilinears(gens, p2f, p2, 2)
        q01 = energy(p1f) - energy(p1)
        q02 = energy(p2) - energy(p2f)
        _CACHE[d] = (gens, P1, P2, q, J1, T1, J2, T2, q01, q02)
    return _CACHE[d]


def difference(d, pres, transverse=True):
    """Coulomb minus Feynman E_9 kernel (/ e^2, both diagrams), times |q|^2, through eta^2."""
    gens, P1, P2, q, J1, T1, J2, T2, q01, q02 = pieces(d)
    n = gens[0].shape[0]
    Qs = sp.expand(sum(c ** 2 for c in q))
    w = q0sq(q01, q02, pres)
    check(f"d={d} ({pres}): q0^2 starts at eta^4", all(sp.expand(w).coeff(ETA, k) == 0 for k in range(4)))
    kron = d6.kron

    def dotq(A):
        return sum((q[k] * A[k + 1] for k in range(d)), sp.zeros(n))

    def dX(A, B, a_on_1):
        """|q|^2 x [A^mu Delta S_mu nu B^nu] with A on electron 1 if a_on_1 (else on 2), 1 (x) 2 order:
        -q0^2 A^0 B^0 / eta^2 + (A.q)(B.q)."""
        if a_on_1:
            first, second = (A[0], B[0]), (dotq(A), dotq(B))
        else:
            first, second = (B[0], A[0]), (dotq(B), dotq(A))
        line = -(w / ETA ** 2) * kron(*first)
        trans = kron(*second) if transverse else sp.zeros(n * n)
        return (line + trans).applyfunc(lambda x: cut(x, 2))

    q2s = ETA ** 2 * Qs
    # d6's kernel: KA = -[(F1p - F1pp q2/2)(J1.J2) - (F2p/4)(T1.J2)], KB with 1 <-> 2; the same
    # prefactors multiply Delta S.
    DA = -((F1p - F1pp * q2s / 2) * dX(J1, J2, True) - (F2p / 4) * dX(T1, J2, True))
    DB = -((F1p - F1pp * q2s / 2) * dX(J2, J1, False) - (F2p / 4) * dX(T2, J1, False))
    D = (DA + DB).applyfunc(lambda x: cut(x, 2))
    # the Pauli-term current drops: q.T = 0 identically
    qT = (dotq(T1).applyfunc(sp.expand) == sp.zeros(n)) and (dotq(T2).applyfunc(sp.expand) == sp.zeros(n))
    return D, dict(P1=P1, P2=P2, q=q, Qs=Qs, n=n, qT=qT)


def analyse(d, pres):
    D, v = difference(d, pres)
    n = v["n"]
    lo = [D.applyfunc(lambda x: sp.expand(x).coeff(ETA, k)) for k in (0, 1, 2)]
    check(f"d={d} ({pres}): no difference at eta^0 and eta^1", lo[0] == sp.zeros(n * n) and lo[1] == sp.zeros(n * n))
    check(f"d={d}: q.T = 0 identically (the Pauli-term current drops)", v["qT"])
    d2 = lo[2]
    scal = sp.expand(d2[0, 0])
    check(f"d={d} ({pres}): eta^2 difference is spin-independent",
          (d2 - scal * sp.eye(n * n)).applyfunc(sp.expand) == sp.zeros(n * n))
    P1, P2, q = v["P1"], v["P2"], v["q"]
    om1 = sum(P1[k] * q[k] for k in range(d))
    om2 = sum(P2[k] * q[k] for k in range(d))
    w4 = {"a": om1 ** 2, "b": om2 ** 2, "c": om1 * om2, "d": ((om1 + om2) / 2) ** 2}[pres]
    want = sp.expand(-2 * F1p * (om1 * om2 - w4))
    check(f"d={d} ({pres}): difference = -2 F1p (omega1 omega2 - q0^2) / |q|^2", sp.expand(scal - want) == 0)
    # on the shell (P1 - P2).q = 0: substitute one component of P1
    shell_sub = {P1[0]: P2[0] - sum((P1[k] - P2[k]) * q[k] for k in range(1, d)) / q[0]}
    on_shell = sp.simplify(scal.subs(shell_sub)) == 0
    check(f"d={d} ({pres}): difference vanishes on the energy shell", on_shell)
    return scal


def main(outdir=HERE):
    t0 = time.time()
    lines = []

    def out(x=""):
        print(x)
        lines.append(x)

    out("W5 stage D10 part 2: E_9 (the Feynman-gauge row of E_SE's high-energy part) in Coulomb gauge")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("Internal: compares our Coulomb-gauge kernel with our own Feynman-gauge kernel (d6_e9_e11.py).")
    out("No printed coefficient is used or compared.")
    out("")
    rows = {}
    for d in DIMS:
        rows[d] = {}
        for pres in ("a", "b", "c", "d"):
            scal = analyse(d, pres)
            if scal == 0:
                desc = "0 identically (off the shell too)"
            else:
                desc = f"{sp.factor(scal)} / |q|^2  (vanishes on the shell (P1 - P2).q = 0)"
            rows[d][pres] = desc
            out(f"d = {d}, ({pres}): Coulomb - Feynman = {desc}")
        out(f"   ({time.time() - t0:.0f} s)")
    out("")
    zero_same = all((rows[d]["c"] == rows[3]["c"] == "0 identically (off the shell too)") for d in DIMS)
    check("prescription (c) gives 0 identically in d = 3 and 4", zero_same)
    out(f"prescription (c) gives 0 identically in d = 3 and 4: {zero_same}")
    out("So with q0^2 = q01 q02 the Coulomb-gauge E_9 kernel equals d6's Feynman-gauge kernel identically,")
    out("in d = 3 and 4; d6's a0, a1, a2, c, and H_9, are unchanged. With (a), (b), (d) the two differ by")
    out("-2 F1p x (off-shellness) x (nonlocal)/|q|^2, which vanishes on the energy shell.")
    out("")
    out("Negative control: the Coulomb line's q0^2 term without the transverse q_i q_j/|q|^2 term:")
    Dbad, v = difference(3, "c", transverse=False)
    sb = sp.expand(Dbad[0, 0].coeff(ETA, 2))
    P1, P2, q = v["P1"], v["P2"], v["q"]
    shell_sub = {P1[0]: P2[0] - sum((P1[k] - P2[k]) * q[k] for k in range(1, 3)) / q[0]}
    bad_on_shell = sp.simplify(sb.subs(shell_sub)) == 0
    check("negative control: the incomplete Coulomb gauge does not vanish on the shell", not bad_on_shell)
    out(f"   vanishes on the shell: {bad_on_shell} (expected False) -> [pass]")
    out("")
    out(f"checks: {len(CHECKS)} passed, 0 failed")
    out(f"runtime {time.time() - t0:.1f} s")
    res = {
        "stage": "W5 D10 part 2: E_9 in Coulomb gauge against d6_e9_e11.py's Feynman gauge",
        "prescriptions": {
            "a": "q0 = E(p1') - E(p1)",
            "b": "q0 = E(p2) - E(p2')",
            "c": "q0^2 = (E(p1') - E(p1)) (E(p2) - E(p2'))",
            "d": "q0 = average of (a) and (b)",
        },
        "coulomb_minus_feynman_times_q2_at_eta2": {str(d): r for d, r in rows.items()},
        "dimensions": list(DIMS),
        "c_zero_in_every_d": bool(zero_same),
        "checks": [[nm, ok] for nm, ok in CHECKS],
        "notes": ("Exact. Kernels / e^2, both diagrams, through second order in the momenta. Internal: "
                  "no printed value used. With prescription (c) the Coulomb-gauge E_9 kernel equals the "
                  "Feynman-gauge one identically; otherwise they differ off the energy shell only."),
    }
    outdir = Path(outdir)
    (outdir / "d10_e9_gauge.json").write_text(json.dumps(res, indent=2) + "\n")
    (outdir / "d10_e9_gauge_output.txt").write_text("\n".join(lines) + "\n")
    return res


if __name__ == "__main__":
    main()
