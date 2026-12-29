#!/usr/bin/env python3
"""W3b run 3 (2026-12-29; EXPLORATORY under D-007): a KNOWN-ANSWER test of the mechanism behind el2_tail_form.py's
two electron-electron coefficients, on a one-electron analog that can be computed to any k: a hydrogen-like 2p state.
No helium row is read and no value of E_L is formed.

    python helium/w3/el2_tail_hydrogen.py run --text helium/w3/el2_tail_hydrogen.txt --out helium/w3/el2_tail_hydrogen.json

WHY. el2_tail_form.py derives S(k) - D -> E/sqrt(k) for the two small label pieces of P_L2 of a triplet from the
place where the electrons meet: psi -> a.r there (a p wave), X g has degree -1 and X f degree -3, and the free
resolvent of the pair gives the pure number. The helium pairs resolve k <= 30 to 100 only, where the next term is
8 to 15 % of the first, so they cannot test E. The same structure exists for ONE electron in a 2p state at the
nucleus: psi = N (a.r) exp(-Z r/2), H = -lap/2 - Z/r. With the nucleus in the place of the other electron,
    analog of K_direct:  f = (1/2) K grad psi,          g = grad psi      (K = delta/r + r r/r^3 about the nucleus),
    analog of p3_cross:  f = (1/2) grad (lap psi),      g = grad psi,
X g = -(grad V) psi = -Z r (a.r)/r^3 N + ..., and X f leads with -lap/2 [(1/2) K a] N and -Z grad[(a.r)/r^3] N.
The SAME q integrals as el2_tail_form.coefficients, with the kinetic factor c = 1/2 in place of 1 and the charges
-Z in place of +1 (computed here by `predicted`, in SymPy), give for T(k) = <X f|(X + k)^-1|X g>:
    sqrt(k) T(k) -> -(4 sqrt(2) pi/3) Z N^2 = -sqrt(2) Z^6/24      (analog of K_direct;  N^2 = Z^5/(32 pi)),
    sqrt(k) T(k) -> -(4 sqrt(2) pi/3) Z^2 N^2 = -sqrt(2) Z^7/24    (analog of p3_cross).
HOW T(k) IS COMPUTED, with nothing taken from the asymptotic argument. A vector field a F_0(r) + (M a) F_2(r),
M = rhat rhat - 1/3, has an s-wave and a d-wave part; H acts on them as the radial operators H_0 and H_2. SymPy
writes f and g in that form (checked against the Cartesian fields), applies H_l - E pointwise, and keeps the one
delta function, -(1/2) lap of the 1/r part of F_0. Then for each k the two radial equations
    (H_l - E + k) u_l = X g_l      are solved by finite differences on a logarithmic grid (r from 1e-9 to 80/Z),
and  T(k) = 4 pi int r^2 Xf_0 u_0 dr + (delta coefficient) u_0(0) + (8 pi/9) int r^2 Xf_2 u_2 dr
(4 pi and 8 pi/9 are the angular integrals of a.a and (M a).(M a) for a unit a). Checks inside: (H_l - E) g_l = X g_l
pointwise (the channels and the commutator at once); the grid halved; and E from a free fit of
y = E + (C ln k + D')/sqrt(k) through three k, beside the prediction.
What this does NOT test: the two-electron setting itself (the relative coordinate with c = 1, the label pairing,
the identification of |a|^2 with Q_6T/(4 pi)); those are the derivation's own steps.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import el2_tail_form as tf  # noqa: E402

r, Zs = sp.symbols("r Z", positive=True)
KS = (1e2, 1e3, 1e4, 1e5, 1e6, 1e7)
TRIPLES = ((1e2, 1e3, 1e4), (1e3, 1e4, 1e5), (1e4, 1e5, 1e6), (1e5, 1e6, 1e7))


def predicted():
    """sqrt(k) T(k) per N^2 for the two analogs, from the transforms of el2_tail_form (c = 1/2):
    K analog:  X f~ = (q^2/2)(1/2) F[K] a,  X g~ = -Z F[r (a.r)/r^3];
    p3 analog: X f~ = -Z F[grad((a.r)/r^3)],  X g~ = -Z F[r (a.r)/r^3]."""
    ft_K, ft_rar, ft_grad_ar = tf.transforms()
    asq = (tf.AV.T * tf.AV)[0]
    pref = 1 / (2 * sp.pi)**3
    rad = tf.radial(sp.Rational(1, 2))
    t_k = pref * tf.sphere(((sp.Rational(1, 4) * ft_K * tf.AV).T * (-Zs * ft_rar))[0]) * rad
    t_p = pref * tf.sphere(((-Zs * ft_grad_ar).T * (-Zs * ft_rar))[0]) * rad
    return {"K": sp.simplify(t_k * sp.sqrt(tf.KK) / asq), "p3": sp.simplify(t_p * sp.sqrt(tf.KK) / asq)}


_CH = {}
# psi = N (a.r) h(r) with h(0) = 1, and its energy: the 2p state, and (added later in the run, for the reading on
# the logarithm) the 3p state, whose behaviour at the nucleus is the same and whose shape further out is not
STATES = {"2p": (sp.exp(-Zs * r / 2), -Zs**2 / 8), "3p": ((1 - Zs * r / 6) * sp.exp(-Zs * r / 3), -Zs**2 / 18)}


def channels(which, state="2p"):
    """`_channels`, computed once per process."""
    if (which, state) not in _CH:
        _CH[(which, state)] = _channels(which, state)
    return _CH[(which, state)]


def _channels(which, state="2p"):
    """The radial parts (per N) of f and of X g = (H - E) g in the s and d channels, the pointwise X f, the
    coefficient of delta^3(r) in X f (s channel), and the checks. psi = (a.r) h(r), h = exp(-Z r/2)."""
    h, E = STATES[state]

    def from_scalar(F):                 # grad[(a.r) F(r)] = a (F + r F'/3) + (M a) r F'
        return sp.simplify(F + r * sp.diff(F, r) / 3), sp.simplify(r * sp.diff(F, r))

    def H(F, l):
        return sp.simplify(-(sp.diff(F, r, 2) + 2 * sp.diff(F, r) / r) / 2 + (sp.Rational(l * (l + 1), 2) / r**2 - Zs / r - E) * F)

    g0, g2 = from_scalar(h)
    xg0, xg2 = -Zs * h / (3 * r), -Zs * h / r                       # -(grad V) psi = -Z (a.r) r/r^3 h = -(Z h/r)(a/3 + M a)
    checks = {"(H_0 - E) g_0 = X g_0": sp.simplify(H(g0, 0) - xg0) == 0, "(H_2 - E) g_2 = X g_2": sp.simplify(H(g2, 2) - xg2) == 0}
    if which == "K":
        # K a = (1/r)((4/3) a + M a),  K (M a) = (1/r)((2/9) a + (5/3) M a)
        f0 = sp.simplify((sp.Rational(4, 3) * g0 + sp.Rational(2, 9) * g2) / (2 * r))
        f2 = sp.simplify((g0 + sp.Rational(5, 3) * g2) / (2 * r))
    else:
        lap_psi_over_ar = sp.simplify(sp.diff(h, r, 2) + 4 * sp.diff(h, r) / r)     # lap[(a.r) h] = (a.r)(h'' + 4 h'/r)
        checks["lap psi = -2 (E - V) psi"] = sp.simplify(lap_psi_over_ar + 2 * (E + Zs / r) * h) == 0
        f0, f2 = (sp.simplify(x / 2) for x in from_scalar(lap_psi_over_ar))
    res = sp.limit(f0 * r, r, 0)                                   # f_0 -> res/r:  -(1/2) lap (res/r) = 2 pi res delta^3
    return {"f": (f0, f2), "xf": (H(f0, 0), H(f2, 2)), "xg": (xg0, xg2), "delta": 2 * sp.pi * res, "checks": checks}


def map_to_two_electrons():
    """The relative motion of two electrons, -lap_r + 1/r = 2 [-lap_r/2 - Z_eff/r] with Z_eff = -1/2, is this analog
    at k/2:  T_ee(k) = 2 T_H(k/2; Z = -1/2), with (f, g) the analog's for K_direct and (f, -g) for p3_cross. The
    leading terms must then be el2_tail_form's own q integrals (8 pi/3 and 4 pi/3 per |a|^2): an identity in SymPy.
    Returns {piece: (mapped analog, el2_tail_form's)}."""
    pred = predicted()
    own = tf.cached_coefficients()
    half = sp.Rational(1, 2)
    scale = 2 / sp.sqrt(half)                       # 2 T_H(k/2): sqrt(k) T_ee = 2 sqrt(2) [sqrt(k/2) T_H(k/2)]
    return {"K_direct": (sp.simplify(scale * pred["K"].subs(Zs, -half)), own["K_direct, one pairing, per |a|^2"]),
            "p3_cross": (sp.simplify(-scale * pred["p3"].subs(Zs, -half)), own["p3_cross, one pairing, per |a|^2"])}


def gamma_of_fit(c_fit, e_pred, Z=1.0):
    """The analog's y = E [1 + (Z/sqrt(2k)) (gamma ln(2k/Z^2) + delta)]: gamma from the fitted coefficient C of
    ln k/sqrt(k) in y."""
    return c_fit * math.sqrt(2.0) / (e_pred * Z)


def cartesian_checks():
    """The two channel decompositions against the Cartesian fields: grad psi, and (1/2) K grad psi."""
    x, y, z = tf.XS
    R, a, rv = tf.R, tf.AV, tf.RV
    h = sp.exp(-Zs * R / 2)
    psi = (a.T * rv)[0] * h
    M = rv * rv.T / R**2 - sp.eye(3) / 3
    ch = channels("K")
    sub = lambda e: e.subs(r, R)                                                         # noqa: E731
    g = tf.grad(psi)
    g_ch = a * sub(sp.simplify(h.subs(R, r) + r * sp.diff(sp.exp(-Zs * r / 2), r) / 3)) + M * a * sub(r * sp.diff(sp.exp(-Zs * r / 2), r))
    f = sp.Rational(1, 2) * tf.k_matrix() * g
    f_ch = a * sub(ch["f"][0]) + M * a * sub(ch["f"][1])
    return {"grad psi = a g_0 + (M a) g_2": tf.zero_matrix(g - g_ch), "(1/2) K grad psi = a f_0 + (M a) f_2": tf.zero_matrix(f - f_ch)}


def thomas(lower, diag, upper, rhs):
    """The tridiagonal solve (no pivoting: the matrix is diagonally dominant). lower[i] multiplies x[i-1]."""
    n = len(diag)
    c, d = [0.0] * n, [0.0] * n
    lo, di, up, rh = lower.tolist(), diag.tolist(), upper.tolist(), rhs.tolist()
    c[0], d[0] = up[0] / di[0], rh[0] / di[0]
    for i in range(1, n):
        m = di[i] - lo[i] * c[i - 1]
        c[i] = up[i] / m
        d[i] = (rh[i] - lo[i] * d[i - 1]) / m
    x = [0.0] * n
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return np.array(x)


def solve_channel(l, source, k, Z, n, r0=1e-9, rmax=80.0, energy=None):
    """u_l with (H_l - E + k) u_l = source on a logarithmic grid, by second-order finite differences in t = ln r for
    w = chi exp(-t/2), chi = r u:  -w''/2 + [1/8 + l(l+1)/2 - Z r + (k - E) r^2] w = r^(5/2) source."""
    t = np.linspace(math.log(r0), math.log(rmax / Z), n)
    hh = t[1] - t[0]
    rr = np.exp(t)
    E = -Z**2 / 8 if energy is None else energy
    P = 0.125 + l * (l + 1) / 2 - Z * rr + (k - E) * rr**2
    lower = np.full(n, -0.5 / hh**2)
    upper = np.full(n, -0.5 / hh**2)
    diag = 1.0 / hh**2 + P
    rhs = rr**2.5 * source(rr)
    if l == 0:      # regular at the origin: chi ~ r, w' = w/2 (a ghost point)
        upper[0] = -1.0 / hh**2
        diag[0] = 1.0 / hh**2 + P[0] + 0.5 / hh
    w = thomas(lower, diag, upper, rhs)
    return rr, w / np.sqrt(rr), hh


def t_of_k(which, k, Z=1.0, n=40000, state="2p"):
    """T(k)/N^2 of one analog at one k."""
    ch = channels(which, state)
    energy = float(STATES[state][1].subs(Zs, Z))
    rmax = 80.0 if state == "2p" else 160.0
    num = lambda e: sp.lambdify(r, e.subs(Zs, Z), "numpy")                               # noqa: E731
    total = 0.0
    for l, ang in ((0, 4 * math.pi), (2, 8 * math.pi / 9)):
        rr, u, hh = solve_channel(l, num(ch["xg"][l // 2]), k, Z, n, rmax=rmax, energy=energy)
        integrand = rr**3 * num(ch["xf"][l // 2])(rr) * u                               # r^2 dr = r^3 dt
        total += ang * float(np.sum(integrand) - 0.5 * (integrand[0] + integrand[-1])) * hh
        if l == 0:
            total += float(ch["delta"].subs(Zs, Z)) * float(u[0])
    return total


def run(args):
    Z = 1.0
    pred = predicted()
    L = ["W3b run 3, EXPLORATORY (D-007): the p-wave coalescence tail on a hydrogen-like 2p state, a known-answer test of the",
         "mechanism of el2_tail_form.py (el2_tail_hydrogen.py run). No helium row is read. y(k) = sqrt(k) T(k)/N^2.", ""]
    out = {"label": "W3b run 3, exploratory (D-007); a one-electron known-answer test", "Z": Z, "analogs": {}}
    checks = dict(cartesian_checks())
    for which in ("K", "p3"):
        checks.update({f"{which}: {k}": bool(v) for k, v in channels(which)["checks"].items()})
    L += [f"   {'OK  ' if ok else 'FAIL'} {name}" for name, ok in checks.items()] + [""]
    for which, title in (("K", "analog of K_direct: f = (1/2) K grad psi, g = grad psi"),
                         ("p3", "analog of p3_cross: f = (1/2) grad lap psi, g = grad psi")):
        E = float(pred[which].subs(Zs, Z))
        ys = {k: math.sqrt(k) * t_of_k(which, k, Z) for k in KS}
        ys_half = {k: math.sqrt(k) * t_of_k(which, k, Z, n=20000) for k in (KS[1], KS[-2])}
        fits = []
        for tr in TRIPLES:
            e_fit, c_fit, d_fit = tf.free_fit(tr, [ys[k] for k in tr])
            fits.append({"k": list(tr), "E": e_fit, "C": c_fit, "D": d_fit, "relative": e_fit / E - 1})
        out["analogs"][which] = {"predicted_formula": sp.sstr(pred[which]), "predicted": E, "y": {str(k): v for k, v in ys.items()},
                                 "y_half_grid": {str(k): v for k, v in ys_half.items()}, "fits": fits}
        L += [title, f"   predicted limit of y (per N^2): {sp.sstr(pred[which])} = {E:+.6f} at Z = 1",
              "   k        " + "".join("%12g" % k for k in KS),
              "   y(k)     " + "".join("%+12.6f" % ys[k] for k in KS),
              "   y/E - 1  " + "".join("%+12.2e" % (ys[k] / E - 1) for k in KS),
              "   the grid halved moves y by " + ", ".join(f"{ys_half[k] / ys[k] - 1:+.1e} (k = {k:g})" for k in ys_half),
              "   E of a free fit through three k: " + ";  ".join(f"{f['E']:+.6f} ({f['relative']:+.2%}) from k = {f['k'][0]:g}, {f['k'][1]:g}, {f['k'][2]:g}" for f in fits), ""]
    out["checks"] = checks
    # READING (added after the first printout of this script was seen): the coefficient of the logarithm
    mapped = map_to_two_electrons()
    num = tf.numbers("23S")[0]
    L += ["the map to two electrons (relative motion = this analog with Z = -1/2 at k/2; T_ee(k) = 2 T_H(k/2)); leading terms per |a|^2:"]
    L += [f"   {name}: mapped analog {sp.sstr(m)}, el2_tail_form's own {sp.sstr(o)}  ({'the same' if sp.simplify(m - o) == 0 else 'DIFFERENT'})"
          for name, (m, o) in mapped.items()]
    L += ["READING, not used by any rule: the next term. In the analog y = E [1 + (Z/sqrt(2k)) (gamma ln(2k/Z^2) + delta)];",
          "gamma from each free fit, and what the same map would give for C' of the helium piece (the coefficient of ln k/k",
          "in S - D), C' = -E gamma/2, IF the logarithm comes from the coalescence alone (an argument, NOTES.md 41; not derived in code):"]
    out["logarithm"] = {}
    for which, piece in (("K", "K_direct"), ("p3", "p3_cross")):
        a = out["analogs"][which]
        gammas = [gamma_of_fit(f["C"], a["predicted"], Z) for f in a["fits"]]
        out["logarithm"][piece] = {"gamma_by_fit": gammas, "C_prime_from_last_fit": -num[piece] * gammas[-1] / 2}
        L.append(f"   {piece}: gamma = " + ", ".join(f"{g:+.4f}" for g in gammas) + f" (the four fits);  C' = {-num[piece] * gammas[-1] / 2:+.6f}")
    # ADDED LATER IN THE RUN (a reading): does the logarithm's coefficient depend on the state? The 3p state has the
    # same form at the nucleus, psi = N (a.r)(1 - Z r/2 + ...), and another shape and energy further out.
    L += ["", "the same on the 3p state (per its own N^2: the same predicted limit), for the reading on the logarithm:"]
    out["analogs_3p"] = {}
    for which, piece in (("K", "K_direct"), ("p3", "p3_cross")):
        ch3 = channels(which, "3p")
        E = float(pred[which].subs(Zs, Z))
        ys = {k: math.sqrt(k) * t_of_k(which, k, Z, state="3p") for k in KS}
        fits = []
        for tr in TRIPLES:
            e_fit, c_fit, d_fit = tf.free_fit(tr, [ys[k] for k in tr])
            fits.append({"k": list(tr), "E": e_fit, "C": c_fit, "D": d_fit, "relative": e_fit / E - 1, "gamma": gamma_of_fit(c_fit, E, Z)})
        ok = all(bool(v) for v in ch3["checks"].values())
        out["analogs_3p"][which] = {"checks_pass": ok, "y": {str(k): v for k, v in ys.items()}, "fits": fits}
        d2 = out["analogs"][which]["fits"][-1]["D"]
        L += [f"   analog of {piece} ({'checks OK' if ok else 'A CHECK FAILED'}): y(k) = " + ", ".join("%+.6f" % ys[k] for k in KS),
              "      E of the free fits (relative to the prediction): " + ", ".join(f"{f['relative']:+.3%}" for f in fits)
              + ";  gamma = " + ", ".join(f"{f['gamma']:+.4f}" for f in fits)
              + f";  the constant D' of the last fit: {fits[-1]['D']:+.3f} (2p: {d2:+.3f})"]
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run")
    p.add_argument("--text")
    p.add_argument("--out")
    p.set_defaults(fn=run)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
