#!/usr/bin/env python3
"""W3b run 3 (2026-12-29; EXPLORATORY under D-007): the form of the large-k tail of three pieces of P_L2, derived
in SymPy (NOTES.md 40j item 2, 40l). Nothing here changes E_L2, E_L or a verdict of W3. `derive` forms no value
of E_L and reads no row; it derives three coefficients and evaluates them with our own expectation values.

    python helium/w3/el2_tail_form.py derive --text helium/w3/el2_tail_form.txt --out helium/w3/el2_tail_form.json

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
"""
import argparse
import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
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
    c = coefficients()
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


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("derive")
    p.add_argument("--text")
    p.add_argument("--out")
    p.set_defaults(fn=derive)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
