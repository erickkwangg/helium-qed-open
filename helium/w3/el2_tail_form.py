#!/usr/bin/env python3
"""W3b run 3 (2026-12-29; EXPLORATORY under D-007): the form of the large-k tail of three pieces of P_L2, derived
in SymPy (NOTES.md 40j item 2, 40l). Nothing here changes E_L2, E_L or a verdict of W3. `derive` forms no value
of E_L and reads no row; it derives three coefficients and evaluates them with our own expectation values.

    python helium/w3/el2_tail_form.py derive --text helium/w3/el2_tail_form.txt --out helium/w3/el2_tail_form.json
    python helium/w3/el2_tail_form.py read --text helium/w3/el2_tail_rows.txt --out helium/w3/el2_tail_rows.json
    python helium/w3/el2_tail_form.py apply --text helium/w3/el2_fk2_23S.txt --out helium/w3/el2_fk2_23S.json

WHY. Rule FK (el2_p3cross.py) integrates the response of a label piece to a photon energy K and adds a remainder
for the rest, from an ASSUMED law S(k) - D = E/sqrt(k) with E read off the rows at k = K. Half of that remainder
is most of the u of both small pieces of W3b's item 2. Here the law and its coefficient E are DERIVED.

SETTING. For a piece with sources f and g (real vectors, the index summed) the rows give
    c(k) = -k <f|(X + k)^-1|g>,   X = H - E,   and with  1/(X + k) = 1/k - X/k^2 + X (X + k)^-1 X/k^2:
    c(k) = A + D/k + (S(k) - D)/k,   A = -<f|g>,   D = <f|X g>,   S(k) - D = -<X f|(X + k)^-1|X g> = -T(k).
(el2_split.py and el2_p3cross.py: k P = -(3/s) k sum a_n b_n/(omega_n + k); A and D as NOTES.md 37b, 37f.)
T(k) falls like 1/k when X f and X g are square-integrable together. It falls like 1/sqrt(k) when their
singular parts at a coalescence have degrees that add up to -4: then the region r ~ 1/sqrt(k) decides, where
(X + k)^-1 is the FREE resolvent of the two particles that meet (the potential and everything smooth are
smaller by 1/sqrt(k) there). So
    T(k) -> int d^3q/(2 pi)^3  conj(Xf~(q)) . Xg~(q) / (c q^2 + k),      c = 1 (two electrons, relative
    coordinate r = r_1 - r_2: T = -lap_r - lap_R/4),  c = 1/2 (one electron and the nucleus),
with Xf~, Xg~ the Fourier transforms of the leading singular forms, which are homogeneous: the q integral is
then a pure number times 1/sqrt(k). Working in q space keeps the delta functions that the Laplacian of a
1/r-like source carries: X f is "minus the Laplacian of a locally integrable function", whose transform is
q^2 times that function's, with no separate bookkeeping.

THE THREE PIECES (labels as in NOTES.md 37a, 37f; d_a = grad_a; K^ij = delta^ij/r + r^i r^j/r^3).
 (1) "K_direct": f = -(1/2) K d_2 psi with g = d_1 psi, plus (1 <-> 2). A triplet has psi -> a(R).r where the
     electrons meet. X g = -(grad_1 V) psi -> +r (a.r)/r^3 (the nuclear part is smooth there); f -> (1/2) K a,
     so X f -> -lap_r [(1/2) K a].
 (2) "p3_cross": f = (1/2) d_1 lap_1 psi with g = d_2 psi, plus (1 <-> 2). X g = -(grad_2 V) psi -> -r (a.r)/r^3;
     X f = (1/2) [V, d_1 lap_1] psi = -(1/2) d_1[(lap_1 V) psi] - d_1[(grad_1 V).(grad_1 psi)] - (1/2) (d_1 V) lap_1 psi
     -> +grad[(a.r)/r^3]  (the first term has delta^3(r) psi = 0 for a triplet; the third is one power softer).
 (3) "K_all" (the K part as a whole, a case whose rows reach k = 10^4: the check of the method): f = -(1/2) K (d_1 +
     d_2) psi, g = (d_1 + d_2) psi. The electron-electron parts cancel in X g; the tail comes from the nuclei.
     At r_1 -> 0: X g -> -Z psi_0 r_1/r_1^3, X f -> +(Z/2) psi_0 K(r_2) r_1/r_1^3, psi_0 = psi(0, r_2).
WHAT `derive` DOES, all in SymPy:
  a. the commutator identities above on generic functions; the pointwise identities that write each leading
     form as derivatives of 1/r and of r; the Fourier transforms of 1/r and r (from a Yukawa regulator);
  b. on a model of the coalescence, psi = (a.r)(1 + r/4) (the p-wave cusp of two electrons, itself checked),
     the full pointwise X f of pieces (1) and (2): its r^-3 part is the leading form used, and what is left is
     of degree -2 (it can only give terms ln k/k and 1/k in S - D, not 1/sqrt(k));
  c. the angular and radial q integrals.
RESULT (derived; the numbers follow from our own Q_3 and Q_6T, H3's exact values):
     K_all:     S - D ->  + (4 sqrt(2)/3) Z^2 Q_3 / sqrt(k)      Q_3 = <4 pi delta^3(r_1)/r_2>
     K_direct:  S - D ->  - (4/3) Q_6T / sqrt(k)                 Q_6T = <4 pi p delta^3(r) p>, p = (p_1 - p_2)/2
     p3_cross:  S - D ->  - (2/3) Q_6T / sqrt(k)
The next terms are (C' ln k + D')/k (from the parts of degree -2); they are NOT derived here.

WHAT I KNEW WHEN THIS WAS WRITTEN (not blind): the readings of NOTES.md 40d and 40l: sqrt(k)(S - D) of the pairs
is -0.0405, -0.0429 (K_direct) and -0.0166, -0.0180 (p3_cross) at k = 10, 30, and for K_all 12.6 to 34.7 at
k = 10 to 10^5 (37c). The derivation was done first on paper in the run's reasoning and coded here; the
coefficients above are SymPy's. `read` (added after this file was pushed) puts them beside the rows.

ADDED AFTER `derive` WAS PUSHED (commit 32f693d): `read` AND RULE FK2.

`read` (readings; it forms no value). (i) The known case K_all on the stored rows on antisymmetric functions, with
the row's own A_N and D_N: y(k) = sqrt(k)(S_N - D_N) at k = 10 to 10^5 beside the derived E, and E from a FREE fit
of y = E + (C ln k + D')/sqrt(k) through three k (three triples; 2^3S and 2^3P rows). (ii) The two small pieces on
the matched pairs at k = 3 to 100, with the state's A and with the pair's own A_N, beside their derived E.

RULE FK2 (rule FK with the DERIVED tail). WRITTEN AFTER `read`'s numbers WERE SEEN AND AFTER RULE FK's VALUES; PUSHED
BEFORE `apply` WAS RUN. NOT blind: the rows are rule KD's; I knew rule FK's values (-0.029 54 and -0.014 75), and
from `read`'s printout I had worked out by hand that this rule would move them by about +0.000 16 and -0.000 09,
and that on the known case its estimator is off by about +0.11 at K = 30 where rule FK's was off by -0.93.
  For k >= K:   S(k) - D = E/sqrt(k) + (C' ln k + D')/k,     E DERIVED (above; our own Q_6T),
  with G(k) = k (S(k) - D) - E sqrt(k) = C' ln k + D' read off the pair at k = K and k = K/3:
      C' = [G(K) - G(K/3)]/ln 3,
      remainder(K) = int_K^oo (S - D) dk/k = 2 E/sqrt(K) + [G(K) + C']/K          (exact for that form; a test),
      est2(pair, K) = (4/3 pi) [F(K) + remainder(K)],        F(K) = int_0^K c dk - A K - D ln K  as in rule FK.
  VALUE = est2(W10, K = 30)  (rule FK's pair and cut, unchanged).
  u, added linearly, steps whole and doubled:
      (a) the state, (b) Omega_P, (c) the ladder's density: rule FK's three steps, 2 |step| at K = 30
      (d) the cut: the larger of |est2(W10, 10) - est2(W10, 30)| and |est2(W10, 100) - est2(W10, 30)|
      (e1) the logarithm of the next term: |est2 - est2 with C' = 0| = (4/3 pi) |C'|/K on W10
      (e2) the known case: this same estimator applied to K_all on W10's row on antisymmetric functions at K = 30
           (A_K, D_K2 of the state; the derived E of K_all) against that row's converged plain sum; the error as a
           fraction of that case's remainder, times this piece's (4/3 pi) |remainder|
      (e3) u of the derived E: (4/3 pi)(2/sqrt(K)) |E| times the relative u of Q_6T (twice the step between H3's
           two largest bases)
      (f) the closure offset, (4/3 pi) 3 K |A_N - A| on W10 (rule FK's term; it also covers G(K) and C')
      (g) the quadrature order of A and D, 10 against 8.
  guards (a failure: NO VALUE): rule KD's on the four pairs, WITHOUT its guard on the pair's own plain D_direct
  (NOTES.md 40g: that guard tests the plain sums, which this estimator does not use); and every check of
  `derive` must pass.
  NOT MEASURED: C' and D' are fitted, not derived; terms beyond (C' ln k + D')/k; the known case's tail comes
  from the nuclei, these pieces' from where the electrons meet, so (e2) is a calibration on the only case with
  a known answer, not a bound. The derived E of these two pieces has no numerical check of its own: the pairs
  resolve k <= 30 to 100 only, where the next term is 8 to 15 % of the first (`read`).
  READINGS: est2 on every pair and cut, on the extra pair C8, the known case at five cuts, rule FK's values
  beside, and the finite part of the label-cross part of P_L2 with this rule's two values.
"""
import argparse
import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
Z = 2

x, y, z = sp.symbols("x y z", real=True)
a1, a2, a3 = sp.symbols("a1 a2 a3", real=True)
XS = (x, y, z)
AV = sp.Matrix([a1, a2, a3])
RV = sp.Matrix([x, y, z])
R = sp.sqrt(x**2 + y**2 + z**2)
TH, PH = sp.symbols("theta phi", real=True)
QH = sp.Matrix([sp.sin(TH) * sp.cos(PH), sp.sin(TH) * sp.sin(PH), sp.cos(TH)])      # the unit vector q/|q|


def lap(f):
    return sum(sp.diff(f, v, 2) for v in XS)


def grad(f):
    return sp.Matrix([sp.diff(f, v) for v in XS])


def k_matrix():
    """K^ij = delta^ij/r + r^i r^j/r^3 as a 3x3 matrix of x, y, z."""
    return sp.eye(3) / R + RV * RV.T / R**3


def zero(expr):
    return sp.simplify(expr) == 0


def zero_matrix(m):
    return all(zero(e) for e in m)


# ------------------------------------------------------------------------------------------------
# a. identities

def commutator_identities():
    """On generic functions psi, V of (x, y, z) and H = -c lap + V:
    (i)  H (d_i psi) - d_i (H psi) = -(d_i V) psi;
    (ii) (1/2) [V (d_i lap psi) - d_i lap (V psi)] = -(1/2) d_i[(lap V) psi] - d_i[(grad V).(grad psi)] - (1/2)(d_i V) lap psi."""
    psi = sp.Function("psi")(x, y, z)
    V = sp.Function("V")(x, y, z)
    c = sp.Symbol("c", positive=True)
    H = lambda f: -c * lap(f) + V * f                                                  # noqa: E731
    one = all(zero(H(sp.diff(psi, v)) - sp.diff(H(psi), v) + sp.diff(V, v) * psi) for v in XS)
    two = all(zero(sp.Rational(1, 2) * (V * sp.diff(lap(psi), v) - sp.diff(lap(V * psi), v))
                   - (-sp.Rational(1, 2) * sp.diff(lap(V) * psi, v) - sp.diff((grad(V).T * grad(psi))[0], v)
                      - sp.Rational(1, 2) * sp.diff(V, v) * lap(psi))) for v in XS)
    return {"[H, d] psi = -(dV) psi": bool(one), "(1/2)[V, d lap] psi in three terms": bool(two)}


def pointwise_identities():
    """Away from r = 0: d_i d_j r = delta_ij/r - r_i r_j/r^3, so K = 2 delta/r - dd r and r (a.r)/r^3 = (delta/r - dd r) a;
    (a.r)/r^3 = -a.grad(1/r); tr K = 4/r; K is transverse (d_i K^ij = 0)."""
    K = k_matrix()
    ddr = sp.Matrix(3, 3, lambda i, j: sp.diff(R, XS[i], XS[j]))
    return {
        "K = 2 delta/r - dd r": zero_matrix(K - (2 * sp.eye(3) / R - ddr)),
        "r (a.r)/r^3 = (delta/r - dd r) a": zero_matrix(RV * (AV.T * RV)[0] / R**3 - (sp.eye(3) / R - ddr) * AV),
        "(a.r)/r^3 = -a.grad(1/r)": zero((AV.T * RV)[0] / R**3 + (AV.T * grad(1 / R))[0]),
        "tr K = 4/r": zero(K.trace() - 4 / R),
        "K transverse": all(zero(sum(sp.diff(K[i, j], XS[i]) for i in range(3))) for j in range(3)),
    }


def base_transforms():
    """F[f](q) = int d^3r exp(-i q.r) f(r) = (4 pi/q) int_0^oo r sin(q r) f(r) dr for a radial f. With a Yukawa
    regulator exp(-mu r) and mu -> 0 at q != 0:  F[1/r] = 4 pi/q^2,  F[r] = -8 pi/q^4."""
    r, q, mu = sp.symbols("r q mu", positive=True)
    ft = lambda f: sp.simplify(4 * sp.pi / q * sp.integrate(r * sp.sin(q * r) * f * sp.exp(-mu * r), (r, 0, sp.oo)))  # noqa: E731
    inv_r = sp.limit(ft(1 / r), mu, 0)
    lin_r = sp.limit(ft(r), mu, 0)
    return {"F[1/r] q^2/(4 pi)": sp.simplify(inv_r * q**2 / (4 * sp.pi)), "F[r] q^4/(-8 pi)": sp.simplify(lin_r * q**4 / (-8 * sp.pi))}


# ------------------------------------------------------------------------------------------------
# b. the model of the electron-electron coalescence

def cusp_model():
    """psi_m = (a.r)(1 + r/4): (-lap + 1/r) psi_m has no term of degree 0 (the p-wave cusp of two electrons, reduced
    mass 1/2, potential +1/r). Returns psi_m and the check."""
    ar = (AV.T * RV)[0]
    psi = ar * (1 + R / 4)
    residue = sp.simplify(-lap(psi) + psi / R)            # = (a.r)/4: of degree 1, so the degree-0 term cancels
    return psi, zero(residue - ar / 4)


def _degree_part(expr, degree):
    """lim_{t -> 0} t^(-degree) expr(t n) along a generic ray n = (x, y, z): the homogeneous part of that degree,
    if nothing more singular is present."""
    t = sp.Symbol("t", positive=True)
    scaled = expr.subs({x: t * x, y: t * y, z: t * z}, simultaneous=True)
    return sp.simplify(sp.limit(sp.simplify(scaled * t**(-degree)), t, 0))


def leading_forms_on_the_model():
    """The full pointwise X f on the cusp model (relative coordinate only: grad_1 -> grad, grad_2 -> -grad,
    H -> -lap + 1/r), against the leading forms the q integrals use. Each difference must have NO part of degree -3."""
    psi, cusp_ok = cusp_model()
    K = k_matrix()
    ar = (AV.T * RV)[0]
    H = lambda f: -lap(f) + f / R                                                      # noqa: E731
    # (1) K_direct: f = -(1/2) K d_2 psi = +(1/2) K grad psi_m;   leading form  -lap[(1/2) K a]
    f1 = sp.Rational(1, 2) * K * grad(psi)
    xf1 = f1.applyfunc(H)
    lead1 = (sp.Rational(1, 2) * K * AV).applyfunc(lambda e: -lap(e))
    # (2) p3_cross: f = (1/2) d_1 lap_1 psi = (1/2) grad lap psi_m;   leading form  grad[(a.r)/r^3]
    f2 = sp.Rational(1, 2) * grad(lap(psi))
    xf2 = f2.applyfunc(H)
    lead2 = grad(ar / R**3)
    # X g on the model: -(grad_1 V) psi = +r psi/r^3 (piece 1), -(grad_2 V) psi = -r psi/r^3 (piece 2); degree -1
    xg1 = RV * psi / R**3
    leadg = RV * ar / R**3
    out = {"cusp: (-lap + 1/r)[(a.r)(1 + r/4)] = (a.r)/4": bool(cusp_ok)}
    out["K_direct: X f - lead has no part of degree -3"] = all(_degree_part(e, -3) == 0 for e in (xf1 - lead1))
    out["K_direct: lead is of degree -3 and not zero"] = any(_degree_part(e, -3) != 0 for e in lead1)
    out["p3_cross: X f - lead has no part of degree -3"] = all(_degree_part(e, -3) == 0 for e in (xf2 - lead2))
    out["p3_cross: lead is of degree -3 and not zero"] = any(_degree_part(e, -3) != 0 for e in lead2)
    out["X g - r (a.r)/r^3 has no part of degree -1"] = all(_degree_part(e, -1) == 0 for e in (xg1 - leadg))
    # the same leading form of piece (2) by the commutator route, with psi_0 = a.r alone:
    # -d[(grad V).(grad psi_0)] with V = 1/r, and lap psi_0 = 0
    route2 = -grad((grad(1 / R).T * grad(ar))[0])
    out["p3_cross: the commutator route gives the same leading form"] = zero_matrix(route2 - lead2) and zero(lap(ar))
    return out


# ------------------------------------------------------------------------------------------------
# c. the q integrals

Q = sp.Symbol("q", positive=True)
KK = sp.Symbol("k", positive=True)


def sphere(expr):
    """The integral over the directions of q."""
    return sp.simplify(sp.integrate(sp.integrate(sp.expand(expr) * sp.sin(TH), (TH, 0, sp.pi)), (PH, 0, 2 * sp.pi)))


def radial(c):
    """int_0^oo q^2 dq (1/q^2)/(c q^2 + k): every integrand below is homogeneous of degree -2 in q."""
    return sp.integrate(1 / (c * Q**2 + KK), (Q, 0, sp.oo))


def transforms():
    """The transforms of the leading forms at q = |q| qhat, as (angular vector) x (power of q), from F[1/r] = 4 pi/q^2,
    F[r] = -8 pi/q^4 and d_j -> i q_j.  Returned WITHOUT their power of q: each pair below has degree -2 in all."""
    I3 = sp.eye(3)
    proj = QH * QH.T
    ft_K = 8 * sp.pi * (I3 - proj)                       # F[K] q^2:  2 delta 4 pi/q^2 - (i q)(i q)(-8 pi/q^4)
    ft_rar = 4 * sp.pi * (I3 - 2 * proj) * AV            # F[r (a.r)/r^3] q^2 = (delta 4 pi/q^2 - 8 pi qq/q^4) a
    ft_grad_ar = 4 * sp.pi * QH * (AV.T * QH)[0]         # F[grad((a.r)/r^3)] = (i q)(-i a.q) 4 pi/q^2, degree 0
    return ft_K, ft_rar, ft_grad_ar


_CACHE = {}


def cached_coefficients():
    """`coefficients`, computed once per process (the sphere integrals take a few seconds)."""
    if "c" not in _CACHE:
        _CACHE["c"] = coefficients()
    return _CACHE["c"]


def coefficients():
    """sqrt(k) T(k) for one label pairing, as a multiple of |a|^2 (pieces 1, 2) or of Z^2 psi_0^2 tr K (piece 3)."""
    ft_K, ft_rar, ft_grad_ar = transforms()
    asq = (AV.T * AV)[0]
    pref = 1 / (2 * sp.pi)**3
    # (1) X f~ = q^2 (1/2) F[K] a = (1/2) ft_K a (degree 0);  X g~ = +ft_rar/q^2
    t1 = pref * sphere(((sp.Rational(1, 2) * ft_K * AV).T * ft_rar)[0]) * radial(1)
    # (2) X f~ = ft_grad_ar (degree 0);  X g~ = -ft_rar/q^2
    t2 = pref * sphere((ft_grad_ar.T * (-ft_rar))[0]) * radial(1)
    # (3) one electron at the nucleus, c = 1/2: X g~ = Z psi0 (i q) 4 pi/q^2, X f~ = -(Z/2) psi0 M (i q) 4 pi/q^2 for a
    #     constant symmetric matrix M (= K(r_2)); conj(X f~).X g~ = -(Z^2/2) psi0^2 (4 pi)^2 (qhat.M.qhat)/q^2
    m = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"m{min(i, j)}{max(i, j)}", real=True))
    t3 = pref * sphere(-sp.Rational(1, 2) * (4 * sp.pi)**2 * (QH.T * m * QH)[0]) * radial(sp.Rational(1, 2))
    return {"K_direct, one pairing, per |a|^2": sp.simplify(t1 * sp.sqrt(KK) / asq),
            "p3_cross, one pairing, per |a|^2": sp.simplify(t2 * sp.sqrt(KK) / asq),
            "K_all, one nucleus-electron pair, per Z^2 psi0^2 tr M": sp.simplify(t3 * sp.sqrt(KK) / m.trace())}


def tail_coefficients():
    """E in S(k) - D -> E/sqrt(k) = -sqrt(k) T(k), in the operators of PYP21's Table 4:
    int d^3R |a|^2 = Q_6T/(4 pi) (C4a: Q_6T = 4 pi int |A|^2 for psi ~ r.A), two label pairings;
    int d^3r_2 psi(0, r_2)^2 tr K(r_2) = 4 <delta^3(r_1)/r_2> = Q_3/pi, two nucleus-electron pairs."""
    c = cached_coefficients()
    q3, q6t, zz = sp.symbols("Q3 Q6T Z", positive=True)
    return {"K_direct": sp.simplify(-2 * c["K_direct, one pairing, per |a|^2"] * q6t / (4 * sp.pi)),
            "p3_cross": sp.simplify(-2 * c["p3_cross, one pairing, per |a|^2"] * q6t / (4 * sp.pi)),
            "K_all": sp.simplify(-2 * c["K_all, one nucleus-electron pair, per Z^2 psi0^2 tr M"] * zz**2 * q3 / sp.pi)}, (q3, q6t, zz)


def own_values(state="23S"):
    """Our own Q_3 and Q_6T (H3's exact values on its largest basis)."""
    runs = json.loads((ROOT / "helium/checks/h3" / f"results_{state}.json").read_text())["runs"]
    last = max(runs, key=lambda r: r["omega"])
    grab = lambda v: float(str(v).split()[0].strip("[]").split("+/-")[0])               # noqa: E731
    return {"omega": last["omega"], "N": last["N"], "Q3": grab(last["exact"]["Q3"]), "Q6T": grab(last["exact"]["Q6T"])}


def numbers(state="23S"):
    forms, (q3, q6t, zz) = tail_coefficients()
    own = own_values(state)
    sub = {q3: own["Q3"], q6t: own["Q6T"], zz: Z}
    return {name: float(expr.subs(sub)) for name, expr in forms.items()}, own


def derive(args):
    L = ["W3b run 3, EXPLORATORY (D-007): the large-k tail of three pieces of P_L2, derived in SymPy (el2_tail_form.py derive).",
         "S(k) - D -> E/sqrt(k). No row is read and no value of E_L is formed.", ""]
    checks = {}
    for title, fn in (("a. commutator identities on generic functions", commutator_identities),
                      ("a. pointwise identities away from r = 0", pointwise_identities),
                      ("b. the leading forms on the model of the coalescence", leading_forms_on_the_model)):
        res = fn()
        checks.update(res)
        L += [title] + [f"   {'OK  ' if ok else 'FAIL'} {name}" for name, ok in res.items()]
    base = base_transforms()
    L += ["a. Fourier transforms from a Yukawa regulator (each must be 1)"] + [f"   {name} = {val}" for name, val in base.items()]
    coef = coefficients()
    L += ["", "c. sqrt(k) T(k), the q integrals:"] + [f"   {name}: {val}" for name, val in coef.items()]
    forms, _ = tail_coefficients()
    L += ["", "E, the coefficient of 1/sqrt(k) in S(k) - D:"] + [f"   {name:9s} E = {sp.sstr(expr)}" for name, expr in forms.items()]
    out = {"label": "W3b run 3, exploratory (D-007); derived coefficients, evaluated with our own Q_3 and Q_6T",
           "checks": {k: bool(v) for k, v in checks.items()}, "base_transforms": {k: str(v) for k, v in base.items()},
           "q_integrals": {k: str(v) for k, v in coef.items()}, "E": {k: sp.sstr(v) for k, v in forms.items()}, "numbers": {}}
    for state in ("23S", "23P"):
        num, own = numbers(state)
        out["numbers"][state] = {"inputs": own, "E": num}
        L += ["", f"with our own values for {state[0]}^{state[1]}{state[2]} (H3, Omega = {own['omega']}, N = {own['N']}): "
              f"Q_3 = {own['Q3']:.9f}, Q_6T = {own['Q6T']:.9f}"]
        L += [f"   {name:9s} E = {val:+.6f}" for name, val in num.items()]
    L += ["", "all checks pass" if all(checks.values()) and all(v == 1 for v in base.values()) else "A CHECK FAILED"]
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


# ------------------------------------------------------------------------------------------------
# ADDED AFTER `derive` WAS PUSHED: the rows beside the derived coefficients (`read`) and rule FK2 (`apply`)

KS_ALL = (10.0, 30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 3e4, 1e5)
TRIPLES = ((1e2, 1e3, 1e4), (3e2, 3e3, 3e4), (1e3, 1e4, 1e5))
KS_PIECE = (3.0, 10.0, 30.0, 100.0)
K_VALUE, K_STEPS, FK_PAIRS = 30.0, (10.0, 100.0), ("W10", "W8", "H8", "V10")
DROPPED_GUARD = "D_direct of the pair, relative"


def _mods():
    import el2_kdirect as kd
    import el2_p3cross as fk
    import el2_p_split as eps
    import el2_split as es
    return kd, fk, es, eps


def free_fit(ks, ys):
    """(E, C, D') of y = E + (C ln k + D')/sqrt(k) through three points."""
    import numpy as np
    ks = np.asarray(ks, float)
    m = np.column_stack([np.ones(3), np.log(ks) / np.sqrt(ks), 1 / np.sqrt(ks)])
    return tuple(float(v) for v in np.linalg.solve(m, np.asarray(ys, float)))


def y_own(kp, sums, ks):
    """sqrt(k) (S_N(k) - D_N) of the K part of a row, with the row's own closure and strength."""
    import numpy as np
    ks = np.asarray(ks, float)
    return np.sqrt(ks) * (ks * (kp - sums["A_K_N"]) - sums["D_K_N"])


def remainder_two_points(K, s_K, s_K3, D, E):
    """Rule FK2's remainder int_K^oo (S - D) dk/k for S - D = E/sqrt(k) + (C' ln k + D')/k, from S at K and at K/3.
    Returns (remainder, C', G(K), the remainder with C' = 0)."""
    import math
    g = K * (s_K - D) - E * math.sqrt(K)
    g3 = (K / 3) * (s_K3 - D) - E * math.sqrt(K / 3)
    c = (g - g3) / math.log(3.0)
    lead = 2 * E / math.sqrt(K)
    return lead + (g + c) / K, c, g, lead + g / K


def estimate2(minus, plus, lab, which, K, E):
    """Rule FK2's est2 of one piece on one pair at the cut K, with its parts."""
    kd, fk, _, _ = _mods()
    hi = fk.piece_estimate(minus, plus, lab, which, K)
    lo = fk.piece_estimate(minus, plus, lab, which, K / 3)
    rem, c, g, rem0 = remainder_two_points(K, hi["S"], lo["S"], hi["D"], E)
    return {"K": K, "F": hi["F"], "S": hi["S"], "D": hi["D"], "A": hi["A"], "G": g, "C_log": c, "remainder": rem,
            "est": kd.C2 * (hi["F"] + rem), "est_no_log": kd.C2 * (hi["F"] + rem0), "est_rule_FK": hi["est"],
            "remainder_rule_FK": hi["remainder"], "closure_offset": hi["closure_offset"]}


def known_case2(minus, lab, K, E_all):
    """Rule FK2's estimator on the K part as a whole on one row on antisymmetric functions, against its plain sum."""
    import math
    kd, fk, _, _ = _mods()
    tg = kd.targets(lab)
    a, d = tg["A_minus"], tg["D_minus"]
    pure = -kd.C2 * kd.sums(minus)["L"]

    def f_s(cut):
        c = fk.kp_part(minus, [cut], "K")[0]
        return fk.integral_part(minus, cut, "K") - a * cut - d * math.log(cut), cut * (c - a)
    (F, S), (_, S3) = f_s(K), f_s(K / 3)
    rem, c, g, _ = remainder_two_points(K, S, S3, d, E_all)
    est = kd.C2 * (F + rem)
    return {"K": K, "est": float(est), "plain_sum": pure, "error": float(est - pure), "remainder": float(kd.C2 * rem),
            "error_over_remainder": float((est - pure) / (kd.C2 * rem)), "C_log": float(c),
            "rule_FK_error": float(kd.C2 * (F + 2 * (S - d)) - pure)}


def q6t_relative_u(state="23S"):
    """Twice the relative step of Q_6T between H3's two largest bases."""
    runs = sorted(json.loads((ROOT / "helium/checks/h3" / f"results_{state}.json").read_text())["runs"], key=lambda r: r["omega"])
    grab = lambda v: float(str(v).split()[0].strip("[]").split("+/-")[0])               # noqa: E731
    hi, lo = grab(runs[-1]["exact"]["Q6T"]), grab(runs[-2]["exact"]["Q6T"])
    return 2 * abs(hi - lo) / abs(hi)


def derive_checks_pass():
    stored = json.loads((HERE / "el2_tail_form.json").read_text())
    return all(stored["checks"].values()) and all(v == "1" for v in stored["base_transforms"].values())


def apply_fk2(pairs, labels10, labels8_w10, which, E, E_all, u_rel_E, checks_ok=True):
    """Rule FK2 for one piece on {name: (minus, plus)}. Returns {"value", "u", "terms", ...} or {"no_value": reason}."""
    import math
    kd, fk, _, _ = _mods()
    missing = [k for k in FK_PAIRS if k not in pairs]
    if missing:
        return {"no_value": f"pairs missing: {missing}"}
    if not checks_ok:
        return {"no_value": "a check of `derive` failed"}
    failed = {k: [n for n, (_, _, ok) in kd.guards(*pairs[k], labels10[k]).items() if not ok and n != DROPPED_GUARD]
              for k in FK_PAIRS}
    failed = {k: v for k, v in failed.items() if v}
    if failed:
        return {"no_value": f"guards failed: {failed}"}
    e = {k: estimate2(*pairs[k], labels10[k], which, K_VALUE, E) for k in FK_PAIRS}
    w10 = e["W10"]
    cuts = [estimate2(*pairs["W10"], labels10["W10"], which, K, E)["est"] for K in K_STEPS]
    known = known_case2(pairs["W10"][0], labels10["W10"], K_VALUE, E_all)
    terms = {"(a) the state, 2 |est2(W10) - est2(W8)|": 2 * abs(w10["est"] - e["W8"]["est"]),
             "(b) Omega_P, 2 |est2(V10) - est2(W10)|": 2 * abs(e["V10"]["est"] - w10["est"]),
             "(c) the ladder's density, 2 |est2(H8) - est2(W8)|": 2 * abs(e["H8"]["est"] - e["W8"]["est"]),
             "(d) the cut, K = 10 and 100 against 30": max(abs(v - w10["est"]) for v in cuts),
             "(e1) the logarithm of the next term, |est2 - est2 with C' = 0|": abs(w10["est"] - w10["est_no_log"]),
             "(e2) the known case's relative error times this remainder": abs(known["error_over_remainder"])
             * kd.C2 * abs(w10["remainder"]),
             "(e3) u of the derived E (Q_6T)": kd.C2 * 2 / math.sqrt(K_VALUE) * abs(E) * u_rel_E,
             "(f) the closure offset, (4/3 pi) 3 K |A_N - A|": kd.C2 * 3 * K_VALUE * abs(w10["closure_offset"]),
             "(g) the quadrature order of A and D, 10 against 8": abs(
                 w10["est"] - estimate2(*pairs["W10"], labels8_w10, which, K_VALUE, E)["est"])}
    return {"value": w10["est"], "u": sum(terms.values()), "terms": terms, "K": K_VALUE, "E": E, "known_case": known}


def read(args):
    import numpy as np
    kd, fk, es, eps = _mods()
    L = ["W3b run 3, EXPLORATORY (D-007): the derived tail coefficients beside the stored rows (el2_tail_form.py read).",
         "Readings; no value is formed. y(k) = sqrt(k) (S(k) - D) must tend to the derived E.", ""]
    out = {"label": "W3b run 3, exploratory (D-007); readings", "known_case": {}, "pieces": {}}
    ks = np.array(KS_ALL)
    for state, rows, kp, ksum in (
            ("23S", {n: kd.load_minus(n) for n in FK_PAIRS}, es.kp_k, es.k_sums),
            ("23P", {n: json.loads((eps.ROWS / f"{f}.json").read_text()) for n, f in eps.NAMES.items()}, eps.kp_k, eps.k_sums)):
        E = numbers(state)[0]["K_all"]
        L += [f"KNOWN CASE, the K part as a whole of {state[0]}^{state[1]}{state[2]} (rows on antisymmetric functions; the row's own A_N, D_N): "
              f"derived E = {E:.4f}",
              "   row    y(k) at k = " + "".join("%9g" % k for k in KS_ALL) + "    | E of a free fit through three k (and E/derived - 1)"]
        out["known_case"][state] = {"E_derived": E, "rows": {}}
        for n, row in rows.items():
            yy = y_own(kp(row, ks), ksum(row), ks)
            fits = []
            for tr in TRIPLES:
                e_fit, c_fit, d_fit = free_fit(tr, y_own(kp(row, np.array(tr)), ksum(row), tr))
                fits.append({"k": list(tr), "E": e_fit, "C": c_fit, "D": d_fit, "relative": e_fit / E - 1})
            out["known_case"][state]["rows"][n] = {"y": [float(v) for v in yy], "fits": fits}
            L.append(f"   {n:4s}              " + "".join("%9.3f" % v for v in yy) + "    | "
                     + "   ".join(f"{f['E']:.3f} ({f['relative']:+.1%})" for f in fits))
        L += ["   (the three fits use k = " + "; ".join("%g, %g, %g" % tr for tr in TRIPLES) + ")", ""]
    num = numbers("23S")[0]
    kk = np.array(KS_PIECE)
    names = [n for n in list(kd.NAMES) + list(kd.EXTRA) if kd.plus_path(n).exists()]
    for which in fk.PIECES:
        part, sign, akey, dkey = fk.PIECES[which]
        E = num[which]
        L += [f"{which} of 2^3S on the matched pairs: derived E = {E:+.6f}",
              "   pair   y(k) with the state's A, k = " + "".join("%10g" % k for k in KS_PIECE) + "   | with the pair's own A_N"
              + "   | G(k) = k (S - D) - E sqrt(k), state's A"]
        out["pieces"][which] = {"E_derived": E, "pairs": {}}
        for n in names:
            minus, plus = kd.load_minus(n), kd.load_plus(n)
            lab = kd.label_strengths(minus["omega_s"], 10)
            c = 0.5 * (fk.kp_part(minus, kk, part) + sign * fk.kp_part(plus, kk, part))
            a_n = 0.5 * (fk.closure_part(minus, part) + sign * fk.closure_part(plus, part))
            y_a = np.sqrt(kk) * (kk * (c - lab[akey]) - lab[dkey])
            y_n = np.sqrt(kk) * (kk * (c - a_n) - lab[dkey])
            g = np.sqrt(kk) * (y_a - E)
            out["pieces"][which]["pairs"][n] = {"k": list(KS_PIECE), "y_state_A": [float(v) for v in y_a],
                                                "y_pair_A": [float(v) for v in y_n], "G": [float(v) for v in g]}
            L.append(f"   {n:4s}                             " + "".join("%+10.5f" % v for v in y_a) + "   | "
                     + "".join("%+10.5f" % v for v in y_n) + "   | " + "".join("%+10.5f" % v for v in g))
        L.append("")
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


def apply(args):
    kd, fk, _, _ = _mods()
    pairs = {n: (kd.load_minus(n), kd.load_plus(n)) for n in kd.NAMES if kd.plus_path(n).exists()}
    labels10 = {n: kd.label_strengths(p[0]["omega_s"], 10) for n, p in pairs.items()}
    num = numbers("23S")[0]
    u_rel = q6t_relative_u("23S")
    ok = derive_checks_pass()
    L = ["W3b run 3, EXPLORATORY (D-007): rule FK2, the two small label pieces of E_L2 of helium 2^3S from the matched pairs of",
         "rule KD, by the integral to a fixed k with the DERIVED tail (el2_tail_form.py's docstring). Estimates. NOT blind to the",
         "rows or to rule FK's values. Nothing here changes E_L2, E_L or a verdict of W3. Units: alpha^7 m.", ""]
    out = {"label": "W3b run 3, exploratory (D-007); estimates; rule FK2 of el2_tail_form.py's docstring", "pieces": {}}
    for which in fk.PIECES:
        E = num[which]
        res = apply_fk2(pairs, labels10, kd.label_strengths(10, 8), which, E, num["K_all"], u_rel, ok)
        table = {n: {str(int(K)): estimate2(*pairs[n], labels10[n], which, K, E) for K in (K_STEPS[0], K_VALUE, K_STEPS[1])}
                 for n in pairs}
        out["pieces"][which] = {"rule": res, "table": table}
        L += [f"{which}: derived E = {E:+.6f}; A, D of the state alone (Omega = 10, order 10)",
              "   pair    K      F(K)          G(K)         C'           remainder     est2          rule FK's est   est2 with C' = 0"]
        for n in pairs:
            for K, r in table[n].items():
                L.append(f"   {n:4s} {K:>5s}   {r['F']:+.7f}    {r['G']:+.6f}    {r['C_log']:+.6f}    {r['remainder']:+.7f}    {r['est']:+.6f}     "
                         f"{r['est_rule_FK']:+.6f}       {r['est_no_log']:+.6f}")
        if "value" in res:
            L += [f"   VALUE (rule FK2, W10 at K = {int(K_VALUE)}): {res['value']:+.5f}, u = {res['u']:.5f}   (exploratory estimate; all guards pass)"]
            L += [f"      {k:62s} {v:.5f}" for k, v in res["terms"].items()]
        else:
            L += [f"   NO VALUE: {res['no_value']}"]
        L.append("")
    # readings
    L += ["readings (no u of their own):"]
    known = {str(int(K)): known_case2(pairs["W10"][0], labels10["W10"], K, num["K_all"]) for K in (10.0, 30.0, 100.0, 1000.0, 1e4)}
    out["known_case_W10"] = known
    L += ["   the known case (K part as a whole, W10's row on antisymmetric functions; plain sum %.6f): est2 - plain sum, as a fraction of its"
          % known["30"]["plain_sum"], "   remainder, and rule FK's error beside:"]
    L += [f"      K = {K:>6s}: {r['error']:+.4f} ({r['error_over_remainder']:+.1%});  rule FK: {r['rule_FK_error']:+.4f};  C' = {r['C_log']:+.2f}"
          for K, r in known.items()]
    extra = {}
    for n in kd.EXTRA:
        if kd.plus_path(n).exists():
            minus, plus = kd.load_minus(n), kd.load_plus(n)
            lab = kd.label_strengths(minus["omega_s"], 10)
            extra[n] = {w: estimate2(minus, plus, lab, w, K_VALUE, num[w])["est"] for w in fk.PIECES}
            L.append(f"   the extra pair {n} at K = 30: " + ", ".join(f"{w} {v:+.6f}" for w, v in extra[n].items()))
    out["extra_pairs"] = extra
    rk, rp = (out["pieces"][w]["rule"] for w in ("K_direct", "p3_cross"))
    if "value" in rk and "value" in rp:
        k_all = json.loads((HERE / "el2_split_23S.json").read_text())["value"]
        fk_old = json.loads((HERE / "el2_fk_23S.json").read_text())["pieces"]
        total = k_all["E_L2_K"] - rk["value"] + rp["value"]
        L += [f"   rule FK had: K_direct {fk_old['K_direct']['rule']['value']:+.5f} (u {fk_old['K_direct']['rule']['u']:.5f}), "
              f"p3_cross {fk_old['p3_cross']['rule']['value']:+.5f} (u {fk_old['p3_cross']['rule']['u']:.5f})",
              f"   the finite part of the label-cross part of P_L2: E_L2,K (run 29: {k_all['E_L2_K']:.4f}, u {k_all['u']:.4f}) - K_direct + p3_cross = "
              f"{total:.4f}, the three u added: {k_all['u'] + rk['u'] + rp['u']:.4f}"]
        out["readings"] = {"P_L2_cross_finite_part": total, "u_added": k_all["u"] + rk["u"] + rp["u"],
                           "rule_FK": {w: fk_old[w]["rule"] for w in fk_old}}
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")



def logreading(args):
    """ADDED AFTER RULE FK2 WAS APPLIED (a reading; it forms no value and changes no rule). The coefficient C' of
    ln k/k in S - D, which rule FK2 fits from two k, is read off the one-electron analog (el2_tail_hydrogen.py: gamma
    from its last free fit; C' = -E gamma/2 under the map to two electrons, IF the logarithm comes from the
    coalescence alone). est3 = rule FK2's est2 with that C' in the remainder, and D' = G(k) - C' ln k at K/3 and K,
    which would be one number if nothing beyond (C' ln k + D')/k mattered there."""
    import math
    kd, fk, _, _ = _mods()
    num = numbers("23S")[0]
    analog = json.loads((HERE / "el2_tail_hydrogen.json").read_text())["logarithm"]
    stored = json.loads((HERE / "el2_fk2_23S.json").read_text())["pieces"]
    L = ["W3b run 3, EXPLORATORY (D-007): a reading added after rule FK2 was applied (el2_tail_form.py logreading). No value.",
         "C' of the analog (el2_tail_hydrogen.json) in rule FK2's remainder, on W10:", ""]
    out = {"label": "W3b run 3, exploratory (D-007); a reading; no value", "pieces": {}}
    minus, plus = kd.load_minus("W10"), kd.load_plus("W10")
    lab = kd.label_strengths(minus["omega_s"], 10)
    for which in fk.PIECES:
        E, c_an = num[which], analog[which]["C_prime_from_last_fit"]
        rows = {}
        for K in (K_STEPS[0], K_VALUE):
            r = estimate2(minus, plus, lab, which, K, E)
            g3 = (K / 3) * (fk.piece_estimate(minus, plus, lab, which, K / 3)["S"] - r["D"]) - E * math.sqrt(K / 3)
            est3 = kd.C2 * (r["F"] + 2 * E / math.sqrt(K) + (r["G"] + c_an) / K)
            rows[str(int(K))] = {"C_fit": r["C_log"], "C_analog": c_an, "est2": r["est"], "est3": est3, "shift": est3 - r["est"],
                                 "D_prime_at_K": r["G"] - c_an * math.log(K), "D_prime_at_K_over_3": g3 - c_an * math.log(K / 3)}
        e1 = [v for k, v in stored[which]["rule"]["terms"].items() if k.startswith("(e1)")][0]
        out["pieces"][which] = {"rows": rows, "e1_of_rule_FK2": e1, "u_of_rule_FK2": stored[which]["rule"]["u"]}
        L += [f"{which}: C' of the analog = {c_an:+.6f}"]
        L += [f"   K = {K:>3s}: the rule's fitted C' = {r['C_fit']:+.6f};  est2 = {r['est2']:+.6f}, est3 = {r['est3']:+.6f}, est3 - est2 = {r['shift']:+.6f};  "
              f"D' at K/3 and K: {r['D_prime_at_K_over_3']:+.5f}, {r['D_prime_at_K']:+.5f}" for K, r in rows.items()]
        L += [f"   rule FK2's term (e1) is {e1:.5f} and its u {stored[which]['rule']['u']:.5f}", ""]
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


KPART_CUTS = (100.0, 300.0, 1e3, 3e3, 1e4, 3e4)


def kpart_estimate(kp, integral, A, D, E, K):
    """Rule FK2's estimator for a K part given callables kp(k) = k P_K(k) and integral(K) = int_0^K k P_K dk of one row
    (a principal value below a pole), with A and D of the state alone."""
    import math
    f_s = lambda cut: (integral(cut) - A * cut - D * math.log(cut), cut * (kp(cut) - A))    # noqa: E731
    (F, S), (_, S3) = f_s(K), f_s(K / 3)
    rem, c, _, _ = remainder_two_points(K, S, S3, D, E)
    return (4 / (3 * math.pi)) * (F + rem), c


def kpart(args):
    """ADDED AFTER THE RUN'S RECORD WAS PUSHED (a reading; it forms no value and no u, and changes no rule). Rule FK2's
    estimator applied to the K part AS A WHOLE on every stored row on antisymmetric functions, at six cuts, for 2^3S and
    2^3P, beside each row's plain sum and ratio form (runs 29 and 30; P-167, P-168). For the plain sums a row's missing or
    surplus strength at the top of the ladder is weighed with ln(omega) of about 20; this estimator uses the row up to K only."""
    import math

    import numpy as np
    kd, fk, es, eps = _mods()
    L = ["W3b run 3, EXPLORATORY (D-007): a reading added after the run's record was pushed (el2_tail_form.py kpart). No value, no u.",
         "Rule FK2's estimator on the K part as a whole of each stored row, at six cuts K (hartree); units alpha^7 m.", ""]
    out = {"label": "W3b run 3, exploratory (D-007); a reading; no value", "states": {}}
    # 2^3S: the rows of el2_split_rows, A_K and D_K2 of the state from the label rows (cross + direct)
    rows_s = {n: json.loads((es.ROWS / f"{f}.json").read_text()) for n, f in
              (("W10", "S10_P6_low_r12"), ("W8", "S8_P6_low_r12"), ("H8", "S8_P6_low_r12_half"), ("V10", "S10_P7_low_r12"),
               ("P5", "S8_P5_low_r12"))}
    direct_p = {(r["omega"], r["order"]): r for r in json.loads((HERE / "el2_p_split_direct.json").read_text())["rows"]}
    rows_p = {n: json.loads((eps.ROWS / f"{f}.json").read_text()) for n, f in eps.NAMES.items()}
    for state, rows in (("23S", rows_s), ("23P", rows_p)):
        E = numbers(state)[0]["K_all"]
        L += [f"{state[0]}^{state[1]}{state[2]}: derived E = {E:.4f}",
              "   row    plain sum   ratio form   D_N/D - 1  | est2 at K = " + "".join("%11g" % K for K in KPART_CUTS)]
        rec = {}
        for n, row in rows.items():
            if state == "23S":
                tg = kd.targets(kd.label_strengths(row["omega_s"], 10))
                A, D = tg["A_minus"], tg["D_minus"]
                sums = es.k_sums(row)
                kp = lambda k, row=row: float(es.kp_k(row, [k])[0])                       # noqa: E731
                integral = lambda K, row=row: fk.integral_part(row, K, "K")                 # noqa: E731
            else:
                d = direct_p[(10 if n == "W10" else 8, 10)]
                A, D = d["A_K"], d["D_K2"]
                sums = eps.k_sums(row)
                om, t = eps.k_terms(row)
                kp = lambda k, row=row: float(eps.kp_k(row, [k])[0])                      # noqa: E731
                integral = lambda K, om=om, t=t: -float(np.sum(t * (K - om * np.log(np.abs(1 + K / om)))))   # noqa: E731
            ests = [kpart_estimate(kp, integral, A, D, E, K)[0] for K in KPART_CUTS]
            ratio = -(4 / (3 * math.pi)) * D * sums["ratio"]
            rec[n] = {"plain": sums["pure"], "ratio_form": ratio, "D_rel": sums["D_K_N"] / D - 1, "est2": dict(zip(map(str, KPART_CUTS), ests))}
            L.append(f"   {n:4s}   {sums['pure']:.6f}    {ratio:.6f}   {sums['D_K_N'] / D - 1:+.2e}  |              " + "".join("%11.6f" % v for v in ests))
        spread = {str(K): max(r["est2"][str(K)] for r in rec.values()) - min(r["est2"][str(K)] for r in rec.values()) for K in KPART_CUTS}
        plain = [r["plain"] for r in rec.values()]
        ratio_forms = [r["ratio_form"] for r in rec.values()]
        L += ["   the rows' spread:  plain sums %.6f, ratio forms %.6f  |  est2:   " % (max(plain) - min(plain), max(ratio_forms) - min(ratio_forms))
              + "".join("%11.6f" % spread[str(K)] for K in KPART_CUTS), ""]
        out["states"][state] = {"E_derived": E, "rows": rec, "spread_est2": spread, "spread_plain": max(plain) - min(plain),
                                "spread_ratio_form": max(ratio_forms) - min(ratio_forms)}
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("derive")
    p.add_argument("--text")
    p.add_argument("--out")
    p.set_defaults(fn=derive)
    for name, fn in (("read", read), ("apply", apply), ("logreading", logreading), ("kpart", kpart)):
        p = sub.add_parser(name)
        p.add_argument("--text")
        p.add_argument("--out")
        p.set_defaults(fn=fn)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
