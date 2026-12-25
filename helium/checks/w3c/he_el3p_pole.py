"""W3c (blind checker), run 62: the two poles of the subtracted form's rows of P_L3 for 2³P in the k integral of E_L3
(section 48's prescription carried over), derived in code and tested on a one-electron model; and the ladder's reach
term read from the stored rows (NOTES.md section 75). No helium row is integrated over k here: no QED number, no rule.

The rows (he_2p_sub_rows.py, sections 73 and 74). The integrand of E_L3 is k R(k)/10 = -k Q_N(k), and in ³Pᵒ and ³S

    Q_L(k) = A_L/(k_L - k) + Q_L,smooth(k),   A_L = -c_L (z^T u)(z^T v)/N,

k_s ≈ 0.042 (the 2³S level of the ³S basis) and k_p (the ³Pᵒ basis's own 2³P level; small, of either sign on a basis).
Q_N is linear in the resolvent (no perturbed reference state, unlike P_L1's second term), so its poles are simple and
section 48's (c1) applies: the energy takes the real part of the causal integral, Cauchy's principal value:

    PV int_0^K -k A/(k0 - k) dk = A [K + k0 ln|(K - k0)/k0|]          (P1; any real k0 other than 0 and K)

(minus pole_prescription.py's (d) for 0 < k0 < K; for k0 < 0 the pole lies outside [0, K] and (P1) is the plain
integral). The subtracted sources are u = (E S - H) x_u and v = (E S - H) x_v with b = S x the plain ones, so

    u^T M(k)^-1 v = k^2 b_u^T M(k)^-1 b_v - k x_u^T b_v - x_u^T (E S - H) x_v,   M(k) = H - (E - k) S       (P3)

on any basis: the subtracted rows are k^2 times the direct ones less a linear polynomial in k, so they have the direct
rows' poles and no others, and for an eigenpair (E_z, z) of (H, S), z^T u = (E - E_z) z^T b_u: A_L = k_L^2 A_L^dir.
The own level's term in (P1) is then k_p^2 A^dir [K + k_p ln|(K - k_p)/k_p|], which tends to 0 with k_p (P2): for the
exact 2³P state (k_p = 0) the own level contributes nothing.

Checks (`main`):
  (S1) SymPy, exactly: (P1) as the limit eps -> 0+ of the integral over [0, k0 - eps] and [k0 + eps, K] for
       0 < k0 < K, and as the plain integral for k0 < 0; (P2) the limits k_p -> 0+ and 0- of k_p^2 [K + k_p ln|...|];
       (P3) on symbolic 2 x 2 matrices (H, S symmetric, E, k, x_u, x_v free).
  (M1) The one-electron model of hyd_pole.py (section 48: reference phi the lowest l = 1 state of p^2/2 - 1/r on 16
       functions; the l = 0 channel of p^2/2 - 0.6/r on 24 functions, one level below E, k0 = 0.055, the next at
       -0.080), with subtracted sources as (P3) makes them: u = (E S - H) S^-1 D phi, v = (E S - H) S^-1 D chi (chi a
       second p function), c = -1/15; and an "own level" channel, the l = 1 states of p^2/2 - 1/r on another ladder
       (20 functions), whose lowest level lies a little off E, with u = v = (E S - H) S^-1 b_X, X = z exp(-1.3 r),
       c = 9/50. Path A, the pseudostates (every level's term in closed form, (P1) for the one below E):
           I_A = -c sum_n (z_n^T u)(z_n^T v) G(E_n - E),   G(a) = int_0^K k/(k + a) dk = K - a ln|(K + a)/a|;
       path B, the estimator a rule would use: deflate the lowest level (he_2p_sub_rows' split, mu = 1), (P1) for its
       pole, Gauss-Legendre for -k Q_smooth on the panels of rule HE2P-E2 (P0 = [0, 1] in ln(k + 1/25), P1 = [1, 10^2],
       P2 = [10^2, K] in ln k, K = 10^3; he_kgrid.nodes), 12 and 24 nodes each. Also (M2) the residue ratios
       z^T u/(k0 z^T b_u) and z^T v/(k0 z^T b_v), which (P3) makes 1 for an eigenpair, and two contrasts: the plain rows
       integrated through the pole by the same nodes (no split), and the own level left in the smooth part.
  (R) The reach term (section 74 item 6's Next (1)): the rows k R_N/10 at k = 10^3 to 10^6 and A3_N on omega 3 with
       the ladders std5, std5 + 10240, ... + 655360, parsed from he_2p_sub_rows_output.txt (the first block of each
       ladder; run 61 found the fast and ball blocks equal to every printed digit), their steps per rung and ratios, and
       for the two longest ladders twice the last step (PREREGISTRATION.md section 2's "twice the change between the
       two largest bases") against the geometric tail r/(1 - r) times the last step (an estimate, not a bound).

Run:  python helium/checks/w3c/he_el3p_pole.py            (all three; about 40 s)
      python helium/checks/w3c/he_el3p_pole.py sympy|model|reach
"""
import os
import re
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_kgrid  # noqa: E402
import hyd_pole as hpol  # noqa: E402

ROWS_OUT = os.path.join(HERE, "he_2p_sub_rows_output.txt")
STD5 = ("5", "10", "40", "160", "640", "2560")
RUNGS = ("10240", "40960", "163840", "655360")
BIG_K = ("1000", "10000", "100000", "1000000")


# ---------------------------------------------------------------- (S1): SymPy

def pole_closed(A, k0, K):
    """(P1) PV int_0^K -k A/(k0 - k) dk = A [K + k0 ln|(K - k0)/k0|] (any real k0 other than 0 and K); 0 for A = 0."""
    if A == 0:
        return A * 0
    return A * (K + k0 * mp.log(abs((K - k0) / k0)))


def sympy_checks():
    """(S1): the residuals of (P1), (P2) and (P3), each of which must be 0."""
    k, u = sp.symbols("k u", real=True)
    A = sp.Symbol("A", real=True)
    w, d, eps = sp.symbols("w d epsilon", positive=True)
    out = {}
    # (P1), 0 < k0 = w < K = w + d: k = w + u, the integrand -k A/(w - k) = A (w + u)/u
    f = sp.expand(A * (w + u) / u)
    left = sp.integrate(f, (u, -w, -eps))
    right = sp.integrate(f, (u, eps, d))
    pv = sp.limit(sp.simplify(left + right), eps, 0, "+")
    K = w + d
    out["P1, 0 < k0 < K"] = sp.simplify(sp.expand_log(pv - A * (K + w * sp.log((K - w) / w)), force=True))
    # (P1), k0 = -w < 0: the plain integral of -k A/(-w - k) = A k/(k + w)
    Kp = sp.Symbol("K", positive=True)
    plain = sp.integrate(A * k / (k + w), (k, 0, Kp))
    out["P1, k0 < 0"] = sp.simplify(sp.expand_log(plain - A * (Kp + (-w) * sp.log((Kp + w) / w)), force=True))
    # and the closed form's K-derivative is the integrand at K (k0 = w inside)
    out["P1, d/dK"] = sp.simplify(sp.diff(A * (Kp + w * sp.log((Kp - w) / w)), Kp) - (-Kp * A / (w - Kp)))
    # (P2): k_p^2 [K + k_p ln|(K - k_p)/k_p|] -> 0 from both sides
    kp = sp.Symbol("k_p", positive=True)
    out["P2, k_p -> 0+"] = sp.limit(kp ** 2 * (Kp + kp * sp.log((Kp - kp) / kp)), kp, 0, "+")
    out["P2, k_p -> 0-"] = sp.limit(kp ** 2 * (Kp - kp * sp.log((Kp + kp) / kp)), kp, 0, "+")  # k_p = -kp
    # (P3) on symbolic 2 x 2 matrices
    h11, h12, h22, s11, s12, s22, E, kk = sp.symbols("h11 h12 h22 s11 s12 s22 E k", real=True)
    xu = sp.Matrix(sp.symbols("xu1 xu2", real=True))
    xv = sp.Matrix(sp.symbols("xv1 xv2", real=True))
    H = sp.Matrix([[h11, h12], [h12, h22]])
    S = sp.Matrix([[s11, s12], [s12, s22]])
    AE = E * S - H
    M = H - (E - kk) * S
    Mi = M.inv()
    uu, vv, bu, bv = AE * xu, AE * xv, S * xu, S * xv
    lhs = (uu.T * Mi * vv)[0]
    rhs = kk ** 2 * (bu.T * Mi * bv)[0] - kk * (xu.T * bv)[0] - (xu.T * AE * xv)[0]
    out["P3"] = sp.simplify(sp.together(lhs - rhs))
    return out


# ---------------------------------------------------------------- (M1), (M2): the one-electron model

def _G(a, K):
    """PV int_0^K k/(k + a) dk = K - a ln|(K + a)/a| (a = E_n - E; a < 0 is a level below E)."""
    return K - a * mp.log(abs((K + a) / a))


def _model_channels():
    """The two channels of (M1): {name: dict(H, S, u, v, bu, bv, c)} and E."""
    m = hpol.Model(Zp=1, Zs="0.6")
    E = m.E
    chans = {}
    # the "³S" analog: one level below E
    chi = mp.matrix([[mp.mpf(1)] for _ in range(len(m.zetas))])
    chi = chi / mp.sqrt((chi.T * m.Sp * chi)[0])
    bu, bv = m.D * m.phi, m.D * chi
    AE = E * m.Ss - m.Hs
    xu, xv = mp.lu_solve(m.Ss, bu), mp.lu_solve(m.Ss, bv)
    chans["S"] = dict(H=m.Hs, S=m.Ss, u=AE * xu, v=AE * xv, bu=bu, bv=bv, c=mp.mpf(-1) / 15, shift=None)
    # the "³Pᵒ own level" analog: the reference's own Hamiltonian on another ladder
    zetas = hpol.ladder(20, "0.07", "1.35")
    Sp, Tp, Up = hpol.p_matrices(zetas)
    Hp = Tp - Up
    alpha = mp.mpf("1.3")
    bX = mp.matrix([[8 / (z + alpha) ** 5] for z in zetas])
    xX = mp.lu_solve(Sp, bX)
    uX = (E * Sp - Hp) * xX
    chans["P"] = dict(H=Hp, S=Sp, u=uX, v=uX, bu=bX, bv=bX, c=mp.mpf(9) / 50, shift=None)
    return E, chans


def path_a(E, d, K):
    ev, V = hpol.geneig(d["H"], d["S"])
    total = 0
    for n in range(len(ev)):
        z = V.column(n)
        total += (z.T * d["u"])[0] * (z.T * d["v"])[0] * _G(ev[n] - E, K)
    return -d["c"] * total, [E - e for e in ev[:3]]


def deflate(E, d):
    Ez, z = hpol.lowest(d["H"], d["S"])
    Sz = d["S"] * z
    cu, cv = (z.T * d["u"])[0], (z.T * d["v"])[0]
    k0 = E - Ez
    return dict(Ez=Ez, z=z, Sz=Sz, k0=k0, cu=cu, cv=cv, A=-d["c"] * cu * cv, uperp=d["u"] - Sz * cu,
                vperp=d["v"] - Sz * cv,
                ratio=(cu / (k0 * (z.T * d["bu"])[0]), cv / (k0 * (z.T * d["bv"])[0])))


def _panels(K):
    return (("P0", 0, 1), ("P1", 1, 100), ("P2", 100, K))


def path_b(E, d, df, K, n):
    """(pole term by (P1), smooth part by Gauss-Legendre, the plain rows by the same nodes)."""
    I_s, I_plain = 0, 0
    for p in _panels(K):
        for k, w in he_kgrid.nodes(p, n):
            M = d["H"] - (E - k) * d["S"]
            ys = mp.lu_solve(M + df["Sz"] * df["Sz"].T, df["vperp"])
            I_s += w * (-k) * d["c"] * (df["uperp"].T * ys)[0]
            yp = mp.lu_solve(M, d["v"])
            I_plain += w * (-k) * d["c"] * (d["u"].T * yp)[0]
    return pole_closed(df["A"], df["k0"], mp.mpf(K)), I_s, I_plain


def model_test(K=1000, ns=(12, 24), dps=50):
    out = {}
    with mp.workdps(dps):
        E, chans = _model_channels()
        out["E"] = E
        for name, d in chans.items():
            IA, lows = path_a(E, d, mp.mpf(K))
            df = deflate(E, d)
            res = dict(IA=IA, lows=lows, k0=df["k0"], A=df["A"], ratio=df["ratio"], n=len(d["u"]))
            for n in ns:
                pole, I_s, I_plain = path_b(E, d, df, K, n)
                res[n] = dict(pole=pole, smooth=I_s, IB=pole + I_s, plain=I_plain)
            out[name] = res
    return out


# ---------------------------------------------------------------- (R): the reach term from the stored rows

_NUM = r"\[(-?[0-9.]+(?:e[-+]?[0-9]+)?) \+/- [0-9.e+-]+\]"


def stored_ladders(path=ROWS_OUT, omega=3):
    """{ladder (tuple of rungs): {k string or "A3_N": mpf}} from the first block of each ladder on omega."""
    lines = open(path, encoding="utf-8").read().split("\n")
    head = re.compile(r"^== python he_2p_sub_rows\.py (?:fastrows )?(\d+)((?: [0-9]+)*)(?: \(fprec \d+\))?$")
    out = {}
    for i, line in enumerate(lines):
        m = head.match(line)
        if not m or int(m.group(1)) != omega:
            continue
        lad = tuple(m.group(2).split())
        if lad in out:
            continue
        vals = {}
        for line2 in lines[i + 1:]:
            if line2.startswith("== ") or line2.startswith("# "):
                break
            a = re.match(r"^  A3_N = " + _NUM, line2)
            if a:
                vals["A3_N"] = mp.mpf(a.group(1))
            r = re.match(r"^  k = ([0-9/]+): .*?k R_N/10 = " + _NUM, line2)
            if r:
                vals[r.group(1)] = mp.mpf(r.group(2))
        out[lad] = vals
    return out


def reach(path=ROWS_OUT):
    lads = stored_ladders(path)
    chain = [STD5 + RUNGS[:j] for j in range(len(RUNGS) + 1)]
    missing = [c for c in chain if c not in lads]
    if missing:
        raise SystemExit(f"ladders missing from {path}: {missing}")
    rows = {}
    for key in BIG_K + ("A3_N",):
        vals = [lads[c][key] for c in chain]
        steps = [b - a for a, b in zip(vals[:-1], vals[1:])]
        ratios = [b / a for a, b in zip(steps[:-1], steps[1:])]
        r = ratios[-1]
        rows[key] = dict(vals=vals, steps=steps, ratios=ratios,
                         twice_top=2 * abs(steps[-1]), geo_top=abs(steps[-1]) * r / (1 - r),
                         twice_163840=2 * abs(steps[-2]), geo_163840=abs(steps[-2]) * ratios[-2] / (1 - ratios[-2]))
    return rows


# ---------------------------------------------------------------- printing

def _e(x, n=3):
    return mp.nstr(x, n)


def main(argv):
    what = argv[0] if argv else "all"
    if what in ("all", "sympy"):
        print("(S1) SymPy residuals (each must be 0):")
        for name, val in sympy_checks().items():
            print(f"  {name}: {val}")
    if what in ("all", "model"):
        res = model_test()
        print(f"(M1) one-electron model (hyd_pole.Model, Zs = 0.6; K = 1000; 50 digits); E = {_e(res['E'], 20)}")
        for name in ("S", "P"):
            r = res[name]
            print(f"  channel {name} ({r['n']} functions): lowest E - E_n {', '.join(_e(x, 6) for x in r['lows'])};"
                  f" deflated level k0 = {_e(r['k0'], 12)}, A = {_e(r['A'], 12)}")
            print(f"    (M2) z^T u/(k0 z^T b_u) - 1 = {_e(r['ratio'][0] - 1)}, z^T v/(k0 z^T b_v) - 1 = "
                  f"{_e(r['ratio'][1] - 1)}")
            print(f"    path A (pseudostates) I = {_e(r['IA'], 25)}")
            for n in (12, 24):
                b = r[n]
                print(f"    path B, {n} nodes per panel: pole (P1) {_e(b['pole'], 12)}, smooth {_e(b['smooth'], 20)},"
                      f" I = {_e(b['IB'], 25)}; B - A = {_e(b['IB'] - r['IA'])};"
                      f" plain rows through the pole (no split) - A = {_e(b['plain'] - r['IA'])}")
    if what in ("all", "reach"):
        rows = reach()
        print("(R) omega 3, ladders std5 (+ 10240, 40960, 163840, 655360), from he_2p_sub_rows_output.txt:"
              " steps of k R_N/10 (and A3_N) per rung, ratios of successive steps, and for the ladders to 163840 and"
              " to 655360 twice the last step against the geometric tail r/(1 - r) |last step| (estimates)")
        for key, r in rows.items():
            name = f"k = {key}" if key != "A3_N" else "A3_N"
            print(f"  {name}: value on the top ladder {_e(r['vals'][-1], 12)}; steps "
                  f"{', '.join(_e(s) for s in r['steps'])}; ratios {', '.join(_e(x) for x in r['ratios'])}")
            print(f"    to 163840: twice the last step {_e(r['twice_163840'])}, geometric tail {_e(r['geo_163840'])}"
                  f" (ratio {_e(r['twice_163840'] / r['geo_163840'])});"
                  f" to 655360: {_e(r['twice_top'])}, {_e(r['geo_top'])} (ratio {_e(r['twice_top'] / r['geo_top'])})")


if __name__ == "__main__":
    main(sys.argv[1:])
