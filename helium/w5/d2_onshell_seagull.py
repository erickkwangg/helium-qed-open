"""W5 stage D2, part 5: the on-shell second-order amplitude of a free electron in one static field and one
transverse photon, with the Pauli term, from the Dirac equation, through relative order eta^2.

Task W5 (helium/TASKS.md); NOTES.md 22f item 3 and 32g item 2. Like part 4 (d2_onshell_coulomb2.py, two
static fields), this derives the Dirac side only. It is the input of a check, written after this output is
pushed, of the seagull term of PYP21r's delta H_1 (arXiv:2012.00503v2, eq. trafo3), the part of the
spin-orbit term with pi = p - eA, which D6 part 4 (d6_e5_e6.py) used for E_5 + E_6. This script uses no
printed expression of the paper and compares nothing with it.

What is computed (exact, SymPy; m = 1; d = 3):
  * a static field V(x) = e A^0 = e^{i q.x} and a transverse photon e A = eps e^{i k.x - i omega t},
    eps.k = 0 (unit amplitudes), absorbed by p -> p' = p + q + k; on the energy shell
    omega = E(p') - E(p), E(p) = sqrt(1 + p^2);
  * the Hamiltonian vertices with the Pauli term (F_1 = 1, F_2 = kappa): the static one of part 4,
    V_C(q) = 1 + (kappa/2) gamma^j q^j, and the photon's, V_g = -gamma^0 Gamma^i eps^i with
    Gamma^i = gamma^i - (kappa/4)([gamma^i, gamma^0] omega - [gamma^i, gamma^j] k^j) (stage D2 part 3's vertex);
  * T2_D = sum over the two orders: static field first (intermediate p + q at energy E, denominator
    p^2 - (p + q)^2) and photon first (intermediate p + k at energy E + omega = E(p'), denominator
    p'^2 - (p + k)^2), both exact; spinors with u^dagger u = 1;
  * the split into the positive-energy iteration with the free-spinor vertices and the negative-energy
    part Z, as in part 4;
  * kinematics: k = (0, 0, K3), eps = (e1, e2, 0), q = (a1, a2, a3), p = (P1, P2, P3); omega is its series;
  * every momentum carries one eta (omega starts at eta^2). The numerators are kept through eta^3, so T2
    (leading order eta^-1) is known through eta^1; Z through eta^1.

Checks without the paper:
  1. the photon's first-order on-shell vertex at eta^1 is the textbook Pauli coupling
     -(1/2)(p + p').eps - (i/2)(1 + kappa) sigma.(k x eps) (g = 2(1 + kappa)), and the static one at eta^2 is
     part 4's textbook form;
  2. the split N_D = U_b U_a (E_int + E_k) + (E_int^2 - 1 - k^2) Z through eta^3, for both orders;
  3. T2's numerators vanish at eta^0 (the leading order is eta^-1) and Z has no eta^0 part;
  4. the form of Z at eta^1: a spin part only (no spin-independent part), linear in q and in eps.

Output: helium/w5/d2_onshell_seagull.json and _output.txt.
Run: python helium/w5/d2_onshell_seagull.py   (about a minute)
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d2_onshell_coulomb2 as c2  # noqa: E402  (spinors, static vertex, Dirac Hamiltonian, projectors)

ETA, KAP, I = c2.ETA, c2.KAP, sp.I
NO = 3            # numerators through eta^3
CHECKS = []
P1, P2, P3, A1, A2, A3, K3, E1, E2 = sp.symbols("P1 P2 P3 a1 a2 a3 K3 e1 e2", real=True)
G0, GS, GENS = c2.G0, c2.GS, c2.GENS


def check(name, ok):
    CHECKS.append((name, bool(ok)))
    if not ok:
        raise AssertionError(f"check failed: {name}")


def tr(M, order=NO):
    return c2.trunc(M, order)


def kinematics():
    p = [P1, P2, P3]
    q = [A1, A2, A3]
    k = [0, 0, K3]
    eps = [E1, E2, 0]
    pf = [p[j] + q[j] + k[j] for j in range(3)]
    return p, pf, q, k, eps


def omega(p, pf):
    return c2.trunc_scalar(c2.energy(pf) - c2.energy(p), NO + 1)


def photon_vertex(k, eps, w):
    comm = lambda a, b: a * b - b * a  # noqa: E731
    M = sp.zeros(4)
    for i in range(3):
        G = GS[i] - (KAP / 4) * (comm(GS[i], G0) * w - sum((comm(GS[i], GS[j]) * ETA * k[j] for j in range(3)), sp.zeros(4)))
        M += -eps[i] * (G0 * G)
    return M.applyfunc(sp.expand)


def sandwich(pf, M, pi, order=NO):
    return tr(tr(c2.spinor(pf).H * M, order) * c2.spinor(pi), order)


def amplitude():
    p, pf, q, k, eps = kinematics()
    w = omega(p, pf)
    E, Ef = c2.energy(p), c2.energy(pf)
    Vg, Vc = photon_vertex(k, eps, w), c2.vertex(q)
    up, uf = c2.spinor(p), c2.spinor(pf)
    res = {}
    for name, first, second, kint, Eint in (("C_first", Vc, Vg, [p[j] + q[j] for j in range(3)], E),
                                             ("g_first", Vg, Vc, [p[j] + k[j] for j in range(3)], Ef)):
        Ek = c2.energy(kint)
        D = sp.expand(c2.sq(pf if name == "g_first" else p) - c2.sq(kint))   # E_int^2 - 1 - k^2, / eta^2
        left = tr(uf.H * second)
        right = tr(first * up)
        num = tr(tr(left * (Eint * sp.eye(4) + c2.hdirac(kint))) * right)
        pos = tr(tr(sandwich(pf, second, kint) * sandwich(kint, first, p)) * c2.trunc_scalar(Eint + Ek, NO))
        x = sp.expand(c2.trunc_scalar(Eint + Ek, NO + 1) - 2)
        inv = c2.trunc_scalar(sp.Rational(1, 2) * sum((-x / 2) ** n for n in range(3)), NO)
        Z = tr(tr(tr(left * c2.lam_minus(kint)) * right) * inv, NO - 2)
        res[name] = dict(D=D, num=num, pos=pos, Z=Z)
    return p, pf, q, k, eps, w, res


def main(outdir=HERE):
    t0 = time.time()
    lines = []

    def out(x=""):
        print(x)
        lines.append(x)

    out("W5 stage D2 part 5: on-shell second-order amplitude, one static field and one transverse photon, Dirac with the Pauli term")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("No printed expression of the paper is used or compared.")
    out("")
    p, pf, q, k, eps = kinematics()
    # check 1: textbook photon vertex at eta^1 (absorption p -> p + k, eps.k = 0 built in)
    pk = [p[j] + k[j] for j in range(3)]
    Ug = sandwich(pk, photon_vertex(k, eps, omega(p, pk)), p)
    cg = c2.pauli_components(Ug)
    kxe = [k[1] * eps[2] - k[2] * eps[1], k[2] * eps[0] - k[0] * eps[2], k[0] * eps[1] - k[1] * eps[0]]
    want = [-sum((p[j] + pk[j]) * eps[j] for j in range(3)) / 2] + [-(I / 2) * (1 + KAP) * kxe[j] for j in range(3)]
    check("1a photon vertex at eta^1 = -(1/2)(p + p').eps - (i/2)(1 + kappa) sigma.(k x eps)",
          all(sp.expand(cg[j].coeff(ETA, 1) - want[j]) == 0 for j in range(4)) and
          all(sp.expand(x.coeff(ETA, 0)) == 0 for x in cg))
    out("check 1a (textbook photon vertex) passed; the static vertex was checked in part 4")

    p, pf, q, k, eps, w, res = amplitude()
    out(f"amplitude built ({time.time() - t0:.0f} s)")
    store = {}
    Ztot = sp.zeros(2)
    for name, r in res.items():
        lhs = (r["num"] - r["pos"] - ETA ** 2 * r["D"] * r["Z"]).applyfunc(lambda x: c2.trunc_scalar(x, NO))
        check(f"2 split N_D = U U (E_int + E_k) + D Z through eta^3, {name}", lhs.applyfunc(sp.expand) == sp.zeros(2))
        check(f"3a numerator vanishes at eta^0, {name}", all(sp.expand(x).coeff(ETA, 0) == 0 for x in r["num"]))
        Ztot += r["Z"]
        store[name] = {
            "D_over_eta2": str(r["D"]),
            "N_D": {str(n): [str(sp.expand(x).coeff(ETA, n)) for x in c2.pauli_components(r["num"])] for n in range(NO + 1)},
        }
    out("check 2 (positive/negative-energy split) passed for both orders")
    zc = [sp.expand(x) for x in c2.pauli_components(Ztot)]
    check("3b Z has no eta^0 part", all(x.coeff(ETA, 0) == 0 for x in zc))
    z1 = [sp.expand(x.coeff(ETA, 1)) for x in zc]
    lin = all(sp.Poly(x, A1, A2, A3).is_homogeneous and sp.Poly(x, A1, A2, A3).total_degree() <= 1 for x in z1 if x != 0) \
        and all(sp.Poly(x, E1, E2).total_degree() <= 1 for x in z1 if x != 0)
    check("4 Z at eta^1: no spin-independent part; linear in q and in eps", z1[0] == 0 and lin)
    # readable: Z at eta^1 against the vector q x eps
    qxe = [q[1] * eps[2] - q[2] * eps[1], q[2] * eps[0] - q[0] * eps[2], q[0] * eps[1] - q[1] * eps[0]]
    ratio = None
    if all(sp.expand(qxe[j]) != 0 for j in range(3)):
        rs = [sp.factor(sp.cancel(z1[j + 1] / qxe[j])) for j in range(3)]
        ratio = rs[0] if all(sp.simplify(r - rs[0]) == 0 for r in rs) else None
    out("")
    out("Contact (Z-graph) part of T2 at eta^1, coefficients of 1, sigma^x, sigma^y, sigma^z:")
    for lab, x in zip(["1", "sx", "sy", "sz"], z1):
        out(f"  {lab}: {sp.factor(x)}")
    if ratio is not None:
        out(f"  so Z at eta^1 = ({ratio}) sigma.(q x eps)")
    out("")
    out(f"checks: {len(CHECKS)} passed, 0 failed")
    out(f"runtime {time.time() - t0:.1f} s")
    payload = {
        "stage": "W5 D2 part 5: on-shell second-order amplitude, a static field and a transverse photon (Dirac, Pauli term)",
        "units": "m = 1; unit amplitudes (V = e A^0 = e^{iq.x}, e A = eps e^{ik.x - i omega t}); T2 = sum N_D/(eta^2 D)",
        "kinematics": {"p": "(P1, P2, P3)", "q": "(a1, a2, a3)", "k": "(0, 0, K3)", "eps": "(e1, e2, 0)",
                       "p'": "p + q + k", "omega": "E(p') - E(p)"},
        "orders": store,
        "contact_Z_eta1": {lab: str(sp.factor(x)) for lab, x in zip(["1", "sx", "sy", "sz"], z1)},
        "contact_Z_eta1_over_sigma.(q x eps)": None if ratio is None else str(ratio),
        "checks": [[nm, ok] for nm, ok in CHECKS],
        "notes": "Exact. Internal: no printed expression used.",
    }
    outdir = Path(outdir)
    (outdir / "d2_onshell_seagull.json").write_text(json.dumps(payload, indent=1) + "\n")
    (outdir / "d2_onshell_seagull_output.txt").write_text("\n".join(lines) + "\n")
    return payload


if __name__ == "__main__":
    main()
