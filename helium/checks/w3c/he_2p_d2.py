"""W3c (blind checker), run 44: YPP18 appendix B's printed D_2 of P_L2 for the shared helium 2³P states, with the component
average, against each state's own D(Phi) (he_2p_own_d_shared.py; NOTES.md section 57). Run 44 was blind to the lead
(section 0). No integral over k, no QED number, no rule.

The formula is he_d2.py's transcription (run 6, YPP18 v3 appendix B, arXiv:1808.00806v3; checked there on hydrogen 1s and on
2³S, sections 9 and 14 to 17), written for any state since every operator in it is a scalar, so that its expectation value is
the same in every component of a P state and equals the component average (sum over j of <Phi^j|O|Phi^j>, over
sum_j <Phi^j|Phi^j>). With r = r1 - r2 and x = cos(r1, r):

    D_2 = 2 { -(Z/4) Q62 - Z [ (E/2 - Z^2 (5 - 3 ln 2)/2) d0 + ((3Z - 1)/6) d1 - dp/4 ] + <X1> + (Z/2) Q18 },
    <X1> = Z^2 [ E <r1^-2> + Z <r1^-3>_reg + Z <r1^-2 r2^-1> - <r1^-2 r^-1> - (1/2) <|grad2 Phi|^2 r1^-2>
                 - (1/2) <|grad1 Phi|^2 r1^-2> ],

the factor 2 being (1 <-> 2) (sum_j |Phi^j|^2 is symmetric). For Phi^j = r1^j phi - r2^j phi~, Phi^j(0, r2) = -r2^j g(r2)
with g = phi~(0, r2, r2) (he_2p_b2.at_nucleus), so sum_j |grad2 (r2^j g)|^2 = 3 g^2 + 2 r2 g g' + r2^2 g'^2 and, with
m_n(a, b) = Int_0^oo r2^n a b dr2 and N_b = sum_j <Phi^j|Phi^j> / pi^2 (he_2p_b2.norm_n), exactly:

    d0 = <4 pi delta^3(r1)> = 16 m_4(g, g)/N_b,   d1 = <4 pi delta^3(r1)/r2> = 16 m_3(g, g)/N_b,
    dp = <4 pi delta^3(r1) p2^2> = 16 [3 m_2(g, g) + 2 m_3(g, g') + m_4(g', g')]/N_b.

<X1>'s integrals by he_own_d.fp_integral (closed angular average, Gauss-Legendre in (r1, r2), double precision) on the exact
function dicts sum_j Phi^j Phi^j and sum_ij (grad_e^i Phi^j)^2 (he_2p_own_d's vdot, vgrad, tdot). Its finite part keeps
Int_(r1 > eps) + K ln eps, K the integral of the ln eps coefficient, so appendix A's
<r1^-3>_reg = lim_a [<theta(r1 - a)/r1^3> + 4 pi <delta^3(r1)> (gamma_E + ln a)] = (FP + gamma_E K)/N, and K/N must equal
d0 (printed). The gradient terms converge (grad1 Phi is finite at r1 = 0); their singular coefficients must integrate to
zero (printed). Q62 and Q18 by task H3's quadrature (helium/wavefunctions/quadrature.py, angles first around r1 = 0, the
order the conditionally convergent Q62 needs; m-averaged P-state densities).

Check (S), exact: the non-interacting 1s(Z) 2p(Z) determinant (no e-e term: Q62, Q18, the -1 of 3Z - 1 and <r1^-2 r^-1>
dropped; E = -5Z^2/8) gives D(1s) + D(2p) = Z^6 (9 - 10 ln 2 - 4 ln Z) - Z^6/48: D(1s) is run 1's one-electron value
(hyd_d2.py) and -Z^6/48 is run 42's D(2p) from P_L2's own large-k form (SymPy, he_2p_own_d.noninteracting_check). The
formula's own one-electron 2p value, <X1> of hydrogenic 2p (the delta terms vanish there), is computed in SymPy by
`x1_2p_sympy` and printed beside it; also <r1^-3>_reg against (1/2)(-4 Z^3 ln 2Z + Z^3/24) (SymPy, `r3_sympy`). The e-e terms are tested only by the helium states: D(Phi) - D_2 must shrink as Phi improves,
as it did for 2³S (section 17).

Everything here is an estimate (double-precision quadrature; finite bases); nothing is proved.

Run:  python helium/checks/w3c/he_2p_d2.py [OMEGA ...]    (default 2 to 8; output he_2p_d2_output.txt)
"""
import json
import math
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402
import he_2p_b2 as b2  # noqa: E402  (sets the paths to helium/wavefunctions and R3c's code)
import he_2p_dj as dj  # noqa: E402
import he_2p_own_d as od  # noqa: E402
import he_own_d as OD  # noqa: E402

Q = b2.Q
EULER = 0.57721566490153286061
JSON = os.path.join(HERE, "he_2p_own_d_shared.json")


def _deriv(g):
    out = {}
    for (n, B), c in g.items():
        if n > 0:
            out[(n - 1, B)] = out.get((n - 1, B), Q(0)) + c * n
        out[(n, B)] = out.get((n, B), Q(0)) - c * B
    return out


def _m(n, a, b):
    tot = Q(0)
    for (n1, b1), c1 in a.items():
        for (n2, b2_), c2 in b.items():
            k = n1 + n2 + n
            tot += c1 * c2 * Q(math.factorial(k)) / (b1 + b2_) ** (k + 1)
    return tot


def deltas(pb, x):
    """d0, d1, dp (exact rationals) from g = phi~(0, r2, r2)."""
    g, _ = b2.at_nucleus(pb, x)
    gp = _deriv(g)
    Nb = b2.norm_n(pb, x)
    d0 = 16 * _m(4, g, g) / Nb
    d1 = 16 * _m(3, g, g) / Nb
    dp = 16 * (3 * _m(2, g, g) + 2 * _m(3, g, gp) + _m(4, gp, gp)) / Nb
    return d0, d1, dp


def x1_parts(V, E, Z=2, ee=True, **kw):
    """<X1>'s integrals (floats, over N) and their checks."""
    fm = OD.fm
    rho = od.vdot(V, V)
    N = OD.fp_integral(rho, **kw)[0]
    out = {"N": N}
    out["r1^-2"] = OD.fp_integral(fm(rho, -2, 0, 0), **kw)[0] / N
    fp3, k2, k1, _ = OD.fp_integral(fm(rho, -3, 0, 0), **kw)
    out["r1^-3 FP"] = fp3 / N
    out["K/N"] = k1 / N
    out["r1^-3 c2"] = k2 / N
    out["r1^-3 reg"] = (fp3 + EULER * k1) / N
    out["r1^-2 r2^-1"] = OD.fp_integral(fm(rho, -2, -1, 0), **kw)[0] / N
    out["r1^-2 r^-1"] = OD.fp_integral(fm(rho, -2, 0, -1), **kw)[0] / N if ee else 0.0
    for e in (1, 2):
        T = od.vgrad(V, e)
        gsq = od.tdot(T, T)
        v, c2, c1, _ = OD.fp_integral(fm(gsq, -2, 0, 0), **kw)
        out[f"grad{e}^2 r1^-2"] = v / N
        out[f"grad{e} c2"] = c2 / N
        out[f"grad{e} c1"] = c1 / N
    Ef = float(E)
    out["X1"] = Z ** 2 * (Ef * out["r1^-2"] + Z * out["r1^-3 reg"] + Z * out["r1^-2 r2^-1"] - out["r1^-2 r^-1"]
                          - 0.5 * out["grad2^2 r1^-2"] - 0.5 * out["grad1^2 r1^-2"])
    return out


def d2_formula(E, d0, d1, dp, X1, Z=2, q62=0.0, q18=0.0, ee=True):
    Ef = float(E)
    c3 = (3 * Z - 1) / 6 if ee else Z / 2
    delta_part = -Z * ((Ef / 2 - Z ** 2 * (5 - 3 * math.log(2)) / 2) * d0 + c3 * d1 - dp / 4)
    return 2 * (-(Z / 4) * q62 + delta_part + X1 + (Z / 2) * q18), delta_part


def x1_2p_sympy():
    """<X1> = <(Z^2/r^2)(eps + Z/r)> - (1/2) <grad phi| Z^2/r^2 |grad phi> for the hydrogenic 2p orbital (one electron;
    appendix A's X1 with E - V = eps + Z/r), in SymPy: |grad (R Y)|^2 averaged over m is R'^2 + 2 R^2/r^2."""
    import sympy as sp
    r, Z = sp.symbols("r Z", positive=True)
    R = r * sp.exp(-Z * r / 2)
    norm = sp.integrate(R ** 2 * r ** 2, (r, 0, sp.oo))
    eps = -Z ** 2 / 8
    e1 = sp.integrate(R ** 2 * (eps + Z / r) / r ** 2 * r ** 2, (r, 0, sp.oo)) / norm
    e2 = sp.integrate((sp.diff(R, r) ** 2 + 2 * R ** 2 / r ** 2) / r ** 2 * r ** 2, (r, 0, sp.oo)) / norm
    return sp.simplify(Z ** 2 * e1 - Z ** 2 * e2 / 2)


def r3_sympy(Z):
    """(1/2)(<1s|r^-3|1s>_reg + <2p|r^-3|2p>) for the 1s(Z) 2p(Z) determinant, appendix A's regularization, in SymPy:
    <1s|theta(r - a)/r^3|1s> + 4 pi |1s(0)|^2 (gamma_E + ln a) as a -> 0."""
    import sympy as sp
    r, a = sp.symbols("r a", positive=True)
    Zs = sp.Integer(Z)
    rho1s = Zs ** 3 / sp.pi * sp.exp(-2 * Zs * r)
    tail = sp.expint(1, 2 * Zs * a) * Zs ** 3 / sp.pi           # Int_a^oo rho1s / r dr = (Z^3/pi) E_1(2 Z a)
    assert sp.simplify(sp.diff(tail, a) + rho1s.subs(r, a) / a) == 0
    reg1s = sp.limit(4 * sp.pi * tail + 4 * Zs ** 3 * (sp.EulerGamma + sp.log(a)), a, 0)
    R = r * sp.exp(-Zs * r / 2)
    r3_2p = sp.integrate(R ** 2 / r, (r, 0, sp.oo)) / sp.integrate(R ** 2 * r ** 2, (r, 0, sp.oo))
    return sp.simplify((reg1s + r3_2p) / 2)


def noninteracting(Z):
    """(S): the 1s(Z) 2p(Z) determinant with no e-e term (he_2p_own_d.noninteracting_check's state)."""
    pb, x, V, _ = od.model_state((f"{Fraction(Z, 2)}:{Z}:1",))
    E = Fraction(-5 * Z * Z, 8)
    d0, d1, dp = deltas(pb, x)
    xp = x1_parts(V, E, Z, ee=False)
    D2, dpart = d2_formula(E, float(d0), float(d1), float(dp), xp["X1"], Z, ee=False)
    pred = Z ** 6 * (9 - 10 * math.log(2) - 4 * math.log(Z)) - Z ** 6 / 48
    r3 = float(r3_sympy(Z))
    return dict(D2=D2, pred=pred, r3=xp["r1^-3 reg"], r3_pred=r3, d0=float(d0), xp=xp)


def shared_state(omega, n_quad=16):
    import quadrature as qd
    t0 = time.time()
    st, x = b2.state(omega)
    E = Fraction(st.energy.mid().str(60, radius=False))
    _, _, V = dj.state_functions(st.basis, x)
    d0, d1, dp = deltas(st.basis, x)
    b2d = b2.constants(st.basis, x)["d_m"]
    t1 = time.time()
    xp = x1_parts(V, E, 2, ee=True)
    t2 = time.time()
    ev = qd.expectation_values(st, n=n_quad)
    t3 = time.time()
    D2, dpart = d2_formula(E, float(d0), float(d1), float(dp), xp["X1"], 2, q62=ev["Q62"], q18=ev["Q18"], ee=True)
    return dict(omega=omega, N_P=len(st.basis), E=E, b2d=b2d, d0=d0, d1=d1, dp=dp, xp=xp, q62=ev["Q62"], q18=ev["Q18"],
                qnorm=ev["norm_quadrature"] / ev["norm_exact"] - 1, D2=D2, dpart=dpart, secs=(t1 - t0, t2 - t1, t3 - t2))


def main(omegas):
    mp.mp.dps = 40
    print("# python helium/checks/w3c/he_2p_d2.py " + " ".join(str(o) for o in omegas) + "   (W3c run 44; blind; YPP18 appendix"
          " B's printed D_2 for the shared 2³P states, component average, against the state's own D(Phi); estimates)", flush=True)
    print("(S) the non-interacting 1s(Z) 2p(Z) determinant, e-e terms dropped, E = -5Z^2/8: D_2 against Z^6 (9 - 10 ln 2 -"
          " 4 ln Z) - Z^6/48, and <r1^-3>_reg against (1/2)(-4 Z^3 ln 2Z + Z^3/24):", flush=True)
    x2p = x1_2p_sympy()
    print(f"    the formula's one-electron 2p value (SymPy): <X1>(2p) = {x2p}; run 42's D(2p) = -Z**6/48", flush=True)
    for Z in (1, 2):
        o = noninteracting(Z)
        print(f"    Z = {Z}: D_2 = {o['D2']:.12f}, exact {o['pred']:.12f}: difference {o['D2'] - o['pred']:.1e}; <r1^-3>_reg = "
              f"{o['r3']:.12f}, exact {o['r3_pred']:.12f}: difference {o['r3'] - o['r3_pred']:.1e}; K/N - d0 = "
              f"{o['xp']['K/N'] - o['d0']:.1e}; gradient singular coefficients {o['xp']['grad1 c2']:.1e}, "
              f"{o['xp']['grad1 c1']:.1e}, {o['xp']['grad2 c2']:.1e}, {o['xp']['grad2 c1']:.1e}", flush=True)
    prev = None
    for om in omegas:
        o = shared_state(om)
        data = json.load(open(JSON, encoding="utf-8")) if os.path.exists(JSON) else {}
        xp = o["xp"]
        d0 = float(o["d0"])
        print(f"omega {om}: N_P {o['N_P']}, E = {float(o['E']):.15f}   ({o['secs'][0]:.1f} s state and deltas, {o['secs'][1]:.1f} s"
              f" X1, {o['secs'][2]:.1f} s Q62 and Q18)", flush=True)
        print(f"    d0 = {d0:.12f} (he_2p_b2's d/2 {float(o['b2d']) / 2:.12f}; K/N - d0 = "
              f"{xp['K/N'] - d0:.1e}), d1 = {float(o['d1']):.12f}, dp = {float(o['dp']):.12f}")
        print(f"    <r1^-2> {xp['r1^-2']:.12f}, <r1^-3>_reg {xp['r1^-3 reg']:.12f}, <r1^-2 r2^-1> {xp['r1^-2 r2^-1']:.12f}, "
              f"<r1^-2 r^-1> {xp['r1^-2 r^-1']:.12f}, <|grad1|^2 r1^-2> {xp['grad1^2 r1^-2']:.12f}, <|grad2|^2 r1^-2> "
              f"{xp['grad2^2 r1^-2']:.12f}; gradient singular coefficients {xp['grad1 c2']:.1e}, {xp['grad1 c1']:.1e}, "
              f"{xp['grad2 c2']:.1e}, {xp['grad2 c1']:.1e}; r1^-3 c2 {xp['r1^-3 c2']:.1e}")
        print(f"    <X1> = {xp['X1']:.10f}; delta part {o['dpart']:.10f}; Q62 = {o['q62']:.12f}, Q18 = {o['q18']:.12f} "
              f"(H3's quadrature n = 16; its norm / exact - 1 = {o['qnorm']:.1e})")
        line = f"    D_2 = {o['D2']:.8f}"
        if str(om) in data:
            D = float(data[str(om)]["D"])
            line += f";  D(Phi) = {D:.8f};  D(Phi) - D_2 = {D - o['D2']:.6f}"
        if prev is not None:
            line += f";  step in D_2 from omega {om - 1}: {o['D2'] - prev:.4e}"
        print(line, flush=True)
        prev = o["D2"]


if __name__ == "__main__":
    main([int(a) for a in sys.argv[1:]] or [2, 3, 4, 5, 6, 7, 8])
