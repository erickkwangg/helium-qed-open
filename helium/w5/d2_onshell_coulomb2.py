"""W5 stage D2, part 4: the on-shell second-order amplitude of a free electron in two static potentials,
with the Pauli term, from the Dirac equation, through relative order eta^4.

Task W5 (helium/TASKS.md); NOTES.md 22f item 3 asked for it ("the two-field vertices ... whose on-shell
check needs the Dirac second-order amplitude with the negative-energy intermediate states"). This script
derives that amplitude for two static (Coulomb-type) fields. It is the input of a check, written after this
output is pushed, of the static two-field term of PYP21r's delta H_1 (arXiv:2012.00503v2, eq. trafo3):
the E^2 term, whose kappa part gives the kappa part of E_12 (stage D6 part 4, d6_e5_e6.py). This script uses
no printed expression of the paper and compares nothing with it.

Why second order. To first order in the fields, a Foldy-Wouthuysen (FW) Hamiltonian's matrix element on the
energy shell is the Dirac one (stage D2 parts 2 and 3). A term with two fields (here E^2) is seen only in the
second-order T-matrix: T2_FW = C + sum_k V_FW(p',k) V_FW(k,p) / (E - E_k) (positive-energy states only, C the
two-field contact term), which must equal the Dirac T2 on the energy shell, where the Dirac propagator has
both signs of energy. The split between C and the iteration depends on the version of the FW
transformation (on the one-field vertices off the shell); only the sum is fixed.

What is computed (exact, SymPy; m = 1; d = 3):
  * two static potentials V_a(x) = e A^0_a(x) = e^{i q_a.x} (unit Fourier amplitude), a = 1, 2, absorbed by
    p -> p' = p + q_1 + q_2 at fixed energy E = E(p) = sqrt(1 + p^2); on the shell |p'| = |p|;
  * the Hamiltonian vertex of one static field with the Pauli term, gamma^0 Gamma^0 with
    Gamma^0 = gamma^0 + (i kappa/2) sigma^{0 nu} q_nu (F_1 = 1, F_2 = kappa; the slopes belong to delta H_2),
    which is V(q) = 1 + (kappa/2) gamma^j q^j (q_nu = (0, -q), sigma^{mu nu} = (i/2)[gamma^mu, gamma^nu]);
  * T2_D = sum over the two orders [u(p')^dagger V(q_b) G(E; p + q_a) V(q_a) u(p)], with the Dirac
    propagator G(E; k) = (E + alpha.k + beta)/(E^2 - 1 - k^2) = (E + alpha.k + beta)/(p^2 - k^2) (exact),
    and u the free spinors normalized to u^dagger u = 1 (the free FW transformation maps them to the Pauli
    spinors), as 4 x 2 matrices, so T2 is a 2 x 2 matrix in spin;
  * the split G = Lambda_+(k)/(E - E_k) + Lambda_-(k)/(E + E_k), Lambda_+(k) = u(k) u(k)^dagger:
    T2_D = sum [U(p',k) U(k,p) (E + E_k)/(p^2 - k^2)] + Z, with U(p',p) = u(p')^dagger V(p' - p) u(p) the
    first-order vertex between free spinors (off the shell too), and Z the negative-energy (Z-graph) part,
    which is a polynomial at each order;
  * kinematics: Q = q_1 + q_2 = (0, 0, Q3), p = (P1, P2, -Q3/2), p' = (P1, P2, Q3/2), q_1 = (a1, a2, a3);
    so |p'| = |p| holds identically, and by rotation covariance no generality is lost;
  * a bookkeeping eta: every momentum carries one eta. The numerators are kept through eta^4, so T2 is
    known through eta^2 (its leading order is eta^-2); Z through eta^2.

Stored: the Dirac numerators N_D (per order of absorption) through eta^4, Z through eta^2, as 2 x 2
coefficients of 1 and sigma^x, sigma^y, sigma^z; the free-spinor vertex U is a function here (used again by
the comparison).

Checks without the paper:
  1. the spinors: u^dagger u = 1 and u(k) u(k)^dagger = Lambda_+(k) = (E_k + alpha.k + beta)/(2 E_k), through
     eta^4;
  2. the first-order on-shell vertex U(p', p) (|p'| = |p|) through eta^2 is the textbook
     1 - (1 + 2 kappa) q^2/8 + (i/4)(1 + 2 kappa) sigma.(q x p) (Darwin and spin-orbit with g = 2(1 + kappa));
  3. the split: N_D = U U (E + E_k) + (p^2 - k^2) Z through eta^4, for both orders;
  4. T2's leading orders eta^-2 and eta^-1 have no polynomial (contact) part: Z vanishes at eta^0 and eta^1;
  5. Hermiticity of the two-field contact Z: Z(p', p; q_1, q_2) as an operator kernel (checked as
     Z(p, p'; -q_1, -q_2) = Z(p', p; q_1, q_2)^dagger with the real momenta);
  6. the leading order: T2_D's eta^-2 part is 2 x sum 1/(p^2 - k^2), the Schroedinger Born term;
  7. the form of the result: Z at eta^2 is spin-independent and a kappa-dependent number times q_1.q_2.

Output: helium/w5/d2_onshell_coulomb2.json and _output.txt.
Run: python helium/w5/d2_onshell_coulomb2.py   (under a minute)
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
KAP = d6.KAP
I = sp.I
NORD = 4          # numerators through eta^4
CHECKS = []

P1, P2, Q3, A1, A2, A3 = sp.symbols("P1 P2 Q3 a1 a2 a3", real=True)
S_ = sp.Symbol("s", positive=True)


def check(name, ok):
    CHECKS.append((name, bool(ok)))
    if not ok:
        raise AssertionError(f"check failed: {name}")


def trunc_scalar(x, order):
    x = sp.expand(x)
    return sp.Add(*[x.coeff(ETA, k) * ETA ** k for k in range(order + 1)])


def trunc(M, order):
    return M.applyfunc(lambda x: trunc_scalar(x, order))


def _series(expr, order):
    return sp.expand(sp.series(expr, ETA, 0, order + 1).removeO())


E_SER = _series(sp.sqrt(1 + ETA ** 2 * S_), NORD + 2)                       # E(s)
UP_SER = _series(sp.sqrt((sp.sqrt(1 + ETA ** 2 * S_) + 1) / (2 * sp.sqrt(1 + ETA ** 2 * S_))), NORD + 2)
LO_SER = _series(sp.sqrt((sp.sqrt(1 + ETA ** 2 * S_) + 1) / (2 * sp.sqrt(1 + ETA ** 2 * S_)))
                 / (sp.sqrt(1 + ETA ** 2 * S_) + 1), NORD + 2)
INV2E_SER = _series(1 / (2 * sp.sqrt(1 + ETA ** 2 * S_)), NORD + 2)


def sq(v):
    return sp.expand(sum(c * c for c in v))


def energy(v):
    return trunc_scalar(E_SER.subs(S_, sq(v)), NORD + 2)


GENS = d6.clifford(3)
G0, GS = d6.dirac(GENS)
ALPHA = [G0 * g for g in GS]


def spinor(v):
    """4 x 2 matrix of u(v) for the two spin states; u^dagger u = 1; v scaled by eta."""
    s = sq(v)
    up = UP_SER.subs(S_, s)
    lo = LO_SER.subs(S_, s)
    sv = sum((ETA * v[k] * GENS[k] for k in range(3)), sp.zeros(2))
    return trunc(sp.Matrix(sp.BlockMatrix([[up * sp.eye(2)], [lo * sv]])), NORD + 1)


def vertex(q):
    """Hamiltonian vertex of a static field with unit Fourier amplitude and the Pauli term."""
    return sp.eye(4) + (KAP / 2) * sum((GS[j] * ETA * q[j] for j in range(3)), sp.zeros(4))


def hdirac(k):
    return sum((ALPHA[j] * ETA * k[j] for j in range(3)), sp.zeros(4)) + G0


def U(pf, pi):
    """u(pf)^dagger V(pf - pi) u(pi), off the shell too, through eta^NORD."""
    q = [pf[j] - pi[j] for j in range(3)]
    return trunc(trunc(spinor(pf).H * vertex(q), NORD) * spinor(pi), NORD)


def lam_minus(k):
    Ek = energy(k)
    inv2 = trunc_scalar(INV2E_SER.subs(S_, sq(k)), NORD)
    return trunc((Ek * sp.eye(4) - hdirac(k)) * inv2, NORD)


def kinematics():
    p = [P1, P2, -Q3 / 2]
    pf = [P1, P2, Q3 / 2]
    q1 = [A1, A2, A3]
    q2 = [-A1, -A2, Q3 - A3]
    return p, pf, q1, q2


def pauli_components(M):
    """M = c0 + c . sigma (2 x 2)."""
    c0 = sp.expand(M.trace() / 2)
    cs = [sp.expand((g * M).trace() / 2) for g in GENS]
    return [c0] + cs


def from_components(c):
    return c[0] * sp.eye(2) + sum((c[k + 1] * GENS[k] for k in range(3)), sp.zeros(2))


def amplitude():
    """Per order of absorption (a first, then b): N_D, the positive-energy numerator, Z and D."""
    p, pf, q1, q2 = kinematics()
    E = energy(p)
    up, uf = spinor(p), spinor(pf)
    res = {}
    for name, qa, qb in (("12", q1, q2), ("21", q2, q1)):
        k = [p[j] + qa[j] for j in range(3)]
        Ek = energy(k)
        D = sp.expand(sq(p) - sq(k))                      # times eta^2
        left = trunc(uf.H * vertex(qb), NORD)
        right = trunc(vertex(qa) * up, NORD)
        num = trunc(trunc(left * (E * sp.eye(4) + hdirac(k)), NORD) * right, NORD)
        pos = trunc(trunc(U(pf, k) * U(k, p), NORD) * trunc_scalar(E + Ek, NORD), NORD)
        # Z = u^dag V Lambda_- V u / (E + E_k), through eta^(NORD - 2)
        epek = trunc_scalar(E + Ek, NORD)
        # 1/(E + E_k) = 1/(2 + x), x = E + E_k - 2 = O(eta^2)
        x = sp.expand(epek - 2)
        inv = trunc_scalar(sp.Rational(1, 2) * sum((-x / 2) ** n for n in range(NORD // 2 + 1)), NORD)
        zz = trunc(trunc(left * lam_minus(k), NORD) * right, NORD)
        Z = trunc(zz * inv, NORD - 2)
        res[name] = dict(k=k, D=D, num=num, pos=pos, Z=Z, E=E, Ek=Ek)
    return p, pf, q1, q2, res


def main(outdir=HERE):
    t0 = time.time()
    lines = []

    def out(x=""):
        print(x)
        lines.append(x)

    out("W5 stage D2 part 4: on-shell second-order amplitude in two static fields, Dirac with the Pauli term")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("No printed expression of the paper is used or compared.")
    out("")

    # check 1: spinors
    v = [sp.Symbol("v1", real=True), sp.Symbol("v2", real=True), sp.Symbol("v3", real=True)]
    u = spinor(v)
    check("1a u^dagger u = 1 through eta^4", trunc(u.H * u, NORD) == sp.eye(2))
    Ev = energy(v)
    lamp = trunc((Ev * sp.eye(4) + hdirac(v)) * trunc_scalar(INV2E_SER.subs(S_, sq(v)), NORD), NORD)
    check("1b u u^dagger = Lambda_+ through eta^4", (trunc(u * u.H, NORD) - lamp).applyfunc(sp.expand) == sp.zeros(4))
    check("1c Lambda_+ + Lambda_- = 1", (lamp + lam_minus(v) - sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4))
    out("check 1 (spinors, projectors) passed")

    # check 2: textbook first-order on-shell vertex through eta^2 (|p'| = |p|)
    p, pf, q1, q2 = kinematics()
    U1 = U(pf, p)
    c = pauli_components(U1)
    q = [pf[j] - p[j] for j in range(3)]
    qxp = [q[1] * p[2] - q[2] * p[1], q[2] * p[0] - q[0] * p[2], q[0] * p[1] - q[1] * p[0]]
    want = [1 - (1 + 2 * KAP) * sq(q) * ETA ** 2 / 8] + [I * (1 + 2 * KAP) * qxp[k] * ETA ** 2 / 4 for k in range(3)]
    ok2 = all(sp.expand(trunc_scalar(c[k], 2) - want[k]) == 0 for k in range(4))
    check("2 on-shell U through eta^2 = 1 - (1+2k) q^2/8 + (i/4)(1+2k) sigma.(q x p)", ok2)
    out("check 2 (textbook Darwin and spin-orbit with g = 2(1 + kappa)) passed")

    # the amplitude
    p, pf, q1, q2, res = amplitude()
    out(f"amplitude built ({time.time() - t0:.0f} s)")
    store = {}
    Ztot = sp.zeros(2)
    for name, r in res.items():
        lhs = (r["num"] - r["pos"] - ETA ** 2 * r["D"] * r["Z"]).applyfunc(lambda x: trunc_scalar(x, NORD))
        check(f"3 split N_D = U U (E + E_k) + (p^2 - k^2) Z through eta^4, order {name}",
              lhs.applyfunc(sp.expand) == sp.zeros(2))
        Ztot += r["Z"]
        store[name] = {
            "D_over_eta2": str(r["D"]),
            "N_D": {str(n): [str(sp.expand(x).coeff(ETA, n)) for x in pauli_components(r["num"])]
                    for n in range(NORD + 1)},
            "Z": {str(n): [str(sp.expand(x).coeff(ETA, n)) for x in pauli_components(r["Z"])]
                  for n in range(NORD - 1)},
        }
    out("check 3 (positive/negative-energy split) passed for both orders")
    Ztot = Ztot.applyfunc(sp.expand)
    zc = pauli_components(Ztot)
    check("4 no contact part at eta^0 and eta^1", all(sp.expand(x).coeff(ETA, n) == 0 for x in zc for n in (0, 1)))
    out("check 4 (no contact part below eta^2) passed")

    # check 5: Hermiticity of the contact kernel: Z(p, p'; -q1, -q2) = Z(p', p; q1, q2)^dagger.
    # In these variables, (p, p', q1, q2) -> (p', p, -q1, -q2) is Q3 -> -Q3, a -> -a (P fixed).
    swap = {Q3: -Q3, A1: -A1, A2: -A2, A3: -A3}
    Zsw = Ztot.applyfunc(lambda x: sp.expand(x.subs(swap, simultaneous=True)))
    Zdag = Ztot.H.applyfunc(lambda x: x.subs(sp.conjugate(KAP), KAP))      # kappa is real
    check("5 contact kernel Hermitian", (Zsw - Zdag).applyfunc(sp.expand) == sp.zeros(2))
    out("check 5 (Hermiticity of the contact kernel) passed")

    # check 6: free limit at leading order: N_D at eta^0 = 2 (kappa = 0 or not: kappa enters at eta^1)
    ok6 = all(pauli_components(r["num"])[0].coeff(ETA, 0) == 2 and
              all(x.coeff(ETA, 0) == 0 for x in pauli_components(r["num"])[1:]) for r in res.values())
    check("6 leading numerator is 2 (Schroedinger Born term 2/(p^2 - k^2))", ok6)
    out("check 6 (leading order: the Schroedinger Born term) passed")

    out("")
    out("Contact (Z-graph) part of T2 at eta^2, both orders, coefficients of 1, sigma^x, sigma^y, sigma^z:")
    labels = ["1", "sx", "sy", "sz"]
    zres = {}
    for lab, x in zip(labels, zc):
        x2 = sp.factor(sp.expand(x).coeff(ETA, 2))
        zres[lab] = str(x2)
        out(f"  {lab}: {x2}")
    out("")
    # readable form: the eta^2 contact in terms of q1.q2 (it has no spin part if the check below holds)
    q1q2 = sp.expand(sum(q1[j] * q2[j] for j in range(3)))
    ratio = sp.factor(sp.expand(zc[0]).coeff(ETA, 2) / q1q2)
    spin_free = all(sp.expand(x).coeff(ETA, 2) == 0 for x in zc[1:])
    check("7 the eta^2 contact is spin-independent and proportional to q1.q2",
          spin_free and not ratio.free_symbols - {KAP})
    zres["over_q1.q2"] = str(ratio)
    out(f"  so Z at eta^2 = ({ratio}) q1.q2, no spin part (q1.q2 = {q1q2})")
    out("")
    out(f"checks: {len(CHECKS)} passed, 0 failed")
    out(f"runtime {time.time() - t0:.1f} s")
    payload = {
        "stage": "W5 D2 part 4: on-shell second-order amplitude in two static fields (Dirac, Pauli term)",
        "units": "m = 1; unit Fourier amplitudes; T2 = sum_orders N_D/(eta^2 D) through eta^2",
        "kinematics": {"p": "(P1, P2, -Q3/2)", "p'": "(P1, P2, Q3/2)", "q1": "(a1, a2, a3)",
                       "q2": "(-a1, -a2, Q3 - a3)"},
        "orders": store,
        "contact_Z_eta2": zres,
        "checks": [[nm, ok] for nm, ok in CHECKS],
        "notes": ("Exact. Internal: no printed expression used. N_D per order of absorption ('12': q1 first) "
                  "through eta^4 as coefficients of 1, sigma^x, sigma^y, sigma^z; Z the negative-energy "
                  "part (the contact term in the free-spinor version of the one-field vertex)."),
    }
    outdir = Path(outdir)
    (outdir / "d2_onshell_coulomb2.json").write_text(json.dumps(payload, indent=1) + "\n")
    (outdir / "d2_onshell_coulomb2_output.txt").write_text("\n".join(lines) + "\n")
    return payload


if __name__ == "__main__":
    main()
