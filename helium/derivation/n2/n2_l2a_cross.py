"""N2, run 6: E_L2's one-body-current cross term at first order in the e-e interaction, for 2^3S (pseudo-state sums).

Exploratory (DEVIATIONS.md D-007). ESTIMATE (finite pseudo-state basis; u from basis changes and the large-k tail).
This is ONE piece of T_L,cross (NOTES.md section 7.6, item 1). It is not T_N.

Definition (RBL22 = arXiv:2207.04722v1, bethelog_helike3.tex, SHA-256 324cd37b...bebbeca45, eq:10, eq:13, eq:16):
    P_L2(k) = 2 <delta j G P>,  G = (E - H - k)^-1,  P = p1 + p2,
    delta j^i = -(1/2) sum_a p_a^i p_a^2 - (1/2) sum_{a != b} O_ab^ij p_b^j        (m = alpha = 1 inside the bracket).
The one-body current -(1/2) p_a p_a^2 paired with p_b, a != b, is cross under the vertex label (NOTES.md 4.1). By
exchange symmetry of the triplet,
    k P_1b,cross(k) = -2 k <p1^i p1^2 G p2^i>.
At leading order (hydrogenic 1s2s, no e-e interaction) it is 0 for all k: p1 p1^2 and p2 each move one electron s -> p.
At first order (one 1/r12; the Z^5 coefficient in Z-scaled units) the three parts are those of run 5's M term
(n2_l3first_cross.py: vertex, pwf_L, pwf_R), with X = p p^2 instead of M, Y = p, the dipole (l = 1) part of 1/r12 and
the angular factor a_1 = 1/3. The k-power is 1 (k P = weight x k x <X1 G Y2>), weight -2.

The source. On an s orbital R(r) Y00, p^j p^2 |s> = p^j (phi Y00) = -i phi'(r) xhat^j Y00 with phi = p^2 R =
-(R'' + 2 R'/r) (the same convention as p^j |s> = -i R' xhat^j Y00, source R'). For hydrogenic orbitals phi' =
2 (eps + 1/r) R' - 2 R/r^2, which behaves as 1/r^2 at r = 0: not square-integrable, but in H^-1 of the p channel, so
<chi|source> is finite for every basis function (the basis contains e^(-zeta r), which does not vanish at r = 0) and the
resolvent G(k) maps it into L^2. Two ways to get the weights x_n = <chi_n|p p^2|s>:
    (a) direct overlaps with the singular source (exact integrals with r^-2 and r^-1 terms);
    (b) Galerkin: R' is in the span, so <chi_n|p^2|R'> = 2 (e_n <chi_n|R'> + <chi_n|R'/r>).
They must agree to working precision (check ii). The source norm diverges, so there is no norm check for it.

Large-k form. k P = A + D/k + O(k^-3/2): no G, F (RBL22: G_2 = F_2 = 0) and, as in run 5, no B/sqrt(k) or
C ln k/k in the cross part (NOTES.md 6.5, judgment; tested by fits). The constants:
    A = -2 <delta j P>_cross,1b = 2 <p1^i p1^2 p2^i>          (first order; from the pseudo-state sums, pwf part only);
    D = 2 <delta j (H - E) P>_cross,1b = -2 <p1^i p1^2 (H - E) p2^i> = -2i <p1^i p1^2 (d_2^i V)>
      = -2 int (d_1^i lap_1 psi) (d_2^i V) psi.
The nuclear part of d_2 V is a function of r2 only and drops out (d^i lap is anti-self-adjoint in r1 and psi is real),
so D has no Z (run 2's raw-form statement). With d_2^i (1/r12) = (r1 - r2)^i/r12^3 and the angular average
int dOmega1 dOmega2 xhat1.(r1 - r2)/r12^3 = (4 pi)^2 theta(r1 - r2)/r1^2, at leading order
    D_target = - int_0^inf dr1 int_0^r1 dr2 r2^2 [S_a(r1) R_b(r2) - S_b(r1) R_a(r2)] [R_a(r1) R_b(r2) - R_b(r1) R_a(r2)],
S = (R'' + 2R'/r)' = -phi', (a, b) = (1s, 2s) (exact SymPy and quadrature; check v).

k-integral (RBL22 eq:16; Z-scaled photon energies, theta(k - 1), the beta_L convention of runs 2, 4 and 5):
    E_L2,1b,cross = (2/(3 pi)) int_0^inf dk [k P - A - D theta(k - 1)/k].
Two evaluations:
    (I)  the pseudo-state sums with their own moments (vertex: (a ln a - b ln b)/(b - a); pwf: a ln a), valid when the
         pseudo-state D converges to D_target;
    (II) run 5's fixed-k method: R(k) = k P - A at fixed k from the pseudo-states, exact integral to K, D_target ln K,
         and a fitted tail E k^-3/2 + E2 k^-2.

Degenerate 2s-2p pole. For s = 2s the 2p pseudo-state has Delta = 0. The velocity-form weight <2p|p|2s> is exactly 0
(p = i[h, r] and the hydrogenic 2s, 2p are degenerate), so the doubly degenerate vertex term and the a = 0 pwf_L term
vanish; the code checks that |y_2p(2s)| < 1e-30. Terms with one zero pole are finite and kept.

Checks:
  (i)   a_1 = 1/3 (SymPy); the source phi' from the term-list algebra equals 2 (eps + 1/r) R' - 2 R/r^2;
  (ii)  direct and Galerkin weights x_n agree;
  (iii) the same code with X = Y = p, l = 1 and weight 2 reproduces run 1's alpha^5 l1_cross (1.711 041 519 4e-4);
  (iv)  convergence of A, of k R(k) at fixed k, and of the finite part over the basis range and spacing;
  (v)   the pseudo-state D against the independent D_target, exact (SymPy: -703/162 + ln(3^9/2^8)) and by quadrature.

Run: python helium/derivation/n2/n2_l2a_cross.py [--quick]
"""

import argparse
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "c1-coefficient"))
sys.path.insert(0, str(HERE))
import bethe_log_ps as bl  # noqa: E402  (H2 run 7: Slater-basis pseudo-states, exact one-centre integrals)
import n2_l1ee_cross as l1  # noqa: E402  (run 4: radial double integrals of Slater primitives)
import n2_l3first_cross as l3f  # noqa: E402  (run 5: bases, orbitals, pair list, fits)

mp.mp.dps = 50
HALF = mp.mpf(1) / 2
EPS, RS, DRS, PAIRS, TINY = l3f.EPS, l3f.RS, l3f.DRS, l3f.PAIRS, l3f.TINY
E0 = l3f.E0
KGRID = l3f.KGRID


# ---------------------------------------------------------------- 1. the source p p^2 |s>
def merge(terms):
    """Combine c r^j e^(-a r) terms with equal (j, a); drop zeros."""
    acc = {}
    for (c, j, a) in terms:
        key = (j, mp.nstr(a, 30))
        if key in acc:
            acc[key] = (acc[key][0] + c, j, a)
        else:
            acc[key] = (c, j, a)
    return [t for t in acc.values() if abs(t[0]) > mp.mpf(10) ** -40]


def deriv(terms):
    """d/dr of sum c r^j e^(-a r)."""
    out = []
    for (c, j, a) in terms:
        if j != 0:
            out.append((c * j, j - 1, a))
        out.append((-c * a, j, a))
    return merge(out)


def times_rpow(terms, k):
    return [(c, j + k, a) for (c, j, a) in terms]


def scale(terms, s):
    return [(c * s, j, a) for (c, j, a) in terms]


def p2_radial(R):
    """phi = p^2 R = -(R'' + 2 R'/r) for an s wave."""
    d1 = deriv(R)
    return merge(scale(deriv(d1) + scale(times_rpow(d1, -1), 2), -1))


SRC_P3 = {s: deriv(p2_radial(RS[s])) for s in RS}          # p^j p^2 |s>: source phi'
SRC_P = {s: DRS[s] for s in DRS}                            # p^j |s>:     source R'


def evalt(terms, r):
    return mp.fsum(c * r**j * mp.exp(-a * r) for (c, j, a) in terms)


def check_source():
    """phi' against the hydrogenic form 2 (eps + 1/r) R' - 2 R/r^2 at a few radii (both are exact term lists)."""
    worst = mp.mpf(0)
    for s in RS:
        alt = merge(scale(DRS[s], 2 * EPS[s]) + scale(times_rpow(DRS[s], -1), 2) + scale(times_rpow(RS[s], -2), -2))
        for r in (mp.mpf("0.13"), mp.mpf("0.9"), mp.mpf(3), mp.mpf("11.5")):
            worst = max(worst, abs(evalt(SRC_P3[s], r) - evalt(alt, r)))
    return worst


def angular_a1():
    c = sp.symbols("c")
    return sp.Rational(1, 16) / sp.pi**2 * 8 * sp.pi**2 * sp.integrate(c * c, (c, -1, 1))


# ---------------------------------------------------------------- 2. the p channel
def channel(kmin, kmax, sub):
    b = l3f.basis("p", kmin, kmax, sub)
    E, C = bl.pseudo_states(b, 1)
    nb = len(b)
    wts = {"p": {}, "P3": {}}
    gal_err = mp.mpf(0)
    for s in ("1s", "2s"):
        ovp = bl.overlaps(b, SRC_P[s])
        ov3 = bl.overlaps(b, SRC_P3[s])
        ovr = bl.overlaps(b, times_rpow(SRC_P[s], -1))       # R'/r
        wts["p"][s] = [mp.fsum(C[i, m] * ovp[i] for i in range(nb)) for m in range(nb)]
        wts["P3"][s] = [mp.fsum(C[i, m] * ov3[i] for i in range(nb)) for m in range(nb)]
        gal = [2 * (E[m] * wts["p"][s][m] + mp.fsum(C[i, m] * ovr[i] for i in range(nb))) for m in range(nb)]
        gal_err = max(gal_err, max(abs(g - x) / (1 + abs(x)) for g, x in zip(gal, wts["P3"][s])))
    normerr = mp.fsum(x**2 for x in wts["p"]["1s"]) - bl.source_norms(SRC_P["1s"])
    normerr = max(abs(normerr), abs(mp.fsum(x**2 for x in wts["p"]["2s"]) - bl.source_norms(SRC_P["2s"])))
    # the degenerate 2p pseudo-state relative to 2s: velocity-form weight must vanish
    deg = [m for m in range(nb) if abs(E[m] - EPS["2s"]) < mp.mpf(10) ** -25]
    ydeg = max([abs(wts["p"]["2s"][m]) for m in deg] + [mp.mpf(0)])
    mono = [(1, mp.mpf(1))]
    F = [[(mp.mpf(1), n0, z)] for (n0, z) in b]
    Cm = {}
    for sa in ("1s", "2s"):
        for sbb in ("1s", "2s"):
            Mx = mp.matrix(nb, nb)
            Aa = [l3f.plain(F[i], RS[sa]) for i in range(nb)]
            Ab = [l3f.plain(F[i], RS[sbb]) for i in range(nb)]
            for i in range(nb):
                for j in range(nb):
                    Mx[i, j] = l1.kfun(Aa[i], Ab[j], mono)
            Cm[(sa, sbb)] = C.T * Mx * C
    return dict(E=E, nb=nb, w=wts, C=Cm, gal_err=gal_err, normerr=normerr, ndeg=len(deg), ydeg=ydeg)


# ---------------------------------------------------------------- 3. the sums (k-power 1)
def xlogx(a):
    return mp.mpf(0) if abs(a) < TINY else a * mp.log(a)


def Lv1(a, b):
    """Subtracted k-integral of k/((k + a)(k + b)) - theta(k - 1)/k: (a ln a - b ln b)/(b - a)."""
    if abs(a - b) < mp.mpf(10) ** -25:
        return mp.mpf(0) if abs(a) < TINY else -(mp.log(a) + 1)
    return (xlogx(a) - xlogx(b)) / (b - a)


def poles1(ch, xname, yname, a_l, weight):
    """k P = weight * k * <X_1 G Y_2>_first order as pole lists: vertex (c, a, b): c k/((k + a)(k + b));
    pwf (c, a): c k/(k + a)."""
    E, nb, C = ch["E"], ch["nb"], ch["C"]
    x, y = ch["w"][xname], ch["w"][yname]
    dl = {s: [E[m] - EPS[s] for m in range(nb)] for s in EPS}
    V, P = [], []
    for (s1p, s2p, sgp) in PAIRS:
        for (s1, s2, sg) in PAIRS:
            CV = C[(s1, s2p)]
            CP = C[(s1p, s2p)]
            for n in range(nb):
                for m in range(nb):
                    V.append((weight * HALF * sgp * sg * a_l * x[s1p][n] * y[s2][m] * CV[n, m], dl[s1p][n], dl[s2][m]))
                    cpw = -weight * HALF * sgp * sg * a_l * CP[n, m] * x[s1][n] * y[s2][m] / (E[n] + E[m] - E0)
                    P.append((cpw, dl[s2][m], "L"))
                    P.append((cpw, dl[s1][n], "R"))
    return V, P


def moments(V, P):
    """Pseudo-state A, D, the subtracted integral I (method I) and the parts; the largest doubly degenerate vertex
    coefficient (must be ~0)."""
    out = {k: mp.mpf(0) for k in ("A", "D", "Iv", "Il", "Ir", "Dv", "Dl", "Dr", "Al", "Ar")}
    degc = mp.mpf(0)
    for (c, a, b) in V:
        if abs(a) < TINY and abs(b) < TINY:
            degc = max(degc, abs(c))
            continue
        out["D"] += c
        out["Dv"] += c
        out["Iv"] += c * Lv1(a, b)
    for (c, a, side) in P:
        out["A"] += c
        out["D"] += -c * a
        out["A" + ("l" if side == "L" else "r")] += c
        out["D" + ("l" if side == "L" else "r")] += -c * a
        out["I" + ("l" if side == "L" else "r")] += c * xlogx(a)
    out["I"] = out["Iv"] + out["Il"] + out["Ir"]
    out["degc"] = degc
    return out


def Rk1(V, P, k):
    """R(k) = k P - A for the pole lists (exact for the pseudo-state function)."""
    s = mp.mpf(0)
    for (c, a, b) in V:
        if abs(a) < TINY and abs(b) < TINY:
            continue
        s += c * k / ((k + a) * (k + b))
    for (c, a, _) in P:
        s += -c * a / (k + a)
    return s


def alnq(K, a):
    """a ln((K + a)/a), 0 at a = 0."""
    return mp.mpf(0) if abs(a) < TINY else a * mp.log((K + a) / a)


def intR1(V, P, K):
    """int_0^K R(k) dk, exact for the pole lists."""
    s = mp.mpf(0)
    for (c, a, b) in V:
        if abs(a) < TINY and abs(b) < TINY:
            continue
        if abs(a - b) < mp.mpf(10) ** -25:
            s += c * (mp.log((K + a) / a) - K / (K + a))
        else:
            s += c * (alnq(K, b) - alnq(K, a)) / (b - a)
    for (c, a, _) in P:
        s += -c * alnq(K, a)
    return s


# ---------------------------------------------------------------- 4. the target D (quadrature)
def d_target(dps=30):
    """D_target = - int_0^inf dr1 int_0^r1 dr2 r2^2 [S_a(r1) R_b(r2) - S_b(r1) R_a(r2)] [R_a(r1) R_b(r2) - R_b(r1) R_a(r2)],
    S = -phi' (section 'Large-k form' above), a = 1s, b = 2s."""
    old = mp.mp.dps
    mp.mp.dps = dps
    Ra = lambda r: evalt(RS["1s"], r)
    Rb = lambda r: evalt(RS["2s"], r)
    Sa = lambda r: -evalt(SRC_P3["1s"], r)
    Sb = lambda r: -evalt(SRC_P3["2s"], r)

    def inner(r1):
        f = lambda r2: r2**2 * (Sa(r1) * Rb(r2) - Sb(r1) * Ra(r2)) * (Ra(r1) * Rb(r2) - Rb(r1) * Ra(r2))
        return mp.quad(f, [0, r1])
    val = -mp.quad(inner, [0, mp.mpf(1) / 4, 1, 3, 8, 20, mp.inf])
    mp.mp.dps = old
    return val


def d_exact():
    """The same D_target in exact arithmetic (SymPy): the inner r2 integral is elementary; the outer one is done term by
    term as sum c Gamma(s + j + 1)/a^(s + j + 1) over the terms c r1^j e^(-a r1), with the limit s -> 0 (the individual
    r1^-2 and r1^-1 terms diverge; their poles cancel because the inner integral is O(r1^2) at r1 = 0)."""
    r1, r2, s = sp.symbols("r1 r2 s", positive=True)
    Ra, Rb = 2 * sp.exp(-r1), (1 - r1 / 2) * sp.exp(-r1 / 2) / sp.sqrt(2)

    def S(R):
        return sp.diff(sp.diff(R, r1, 2) + 2 * sp.diff(R, r1) / r1, r1)
    Sa, Sb = S(Ra), S(Rb)
    Ra2, Rb2 = Ra.subs(r1, r2), Rb.subs(r1, r2)
    inner = sp.expand(sp.integrate(sp.expand(r2**2 * (Sa * Rb2 - Sb * Ra2) * (Ra * Rb2 - Rb * Ra2)), (r2, 0, r1)))
    tot = 0
    for t in sp.Add.make_args(inner):
        c, rest = t.as_independent(r1)
        pw, a = sp.Integer(0), sp.Integer(0)
        for f in sp.Mul.make_args(rest):
            if f == r1:
                pw += 1
            elif f.is_Pow and f.base == r1:
                pw += f.exp
            elif isinstance(f, sp.exp):
                a += -sp.expand(f.args[0] / r1)
            else:
                raise ValueError(f)
        tot += c * sp.gamma(s + pw + 1) / a ** (s + pw + 1)
    return sp.simplify(-sp.limit(tot, s, 0))


# ---------------------------------------------------------------- 5. driver
def compute(kmin, kmax, sub, a1):
    t0 = time.time()
    ch = channel(kmin, kmax, sub)
    V, P = poles1(ch, "P3", "p", a1, mp.mpf(-2))
    mo = moments(V, P)
    VB, PB = poles1(ch, "p", "p", a1, mp.mpf(2))     # check (iii): alpha^5 analogue
    mB = moments(VB, PB)
    kR = [k * Rk1(V, P, k) for k in KGRID]
    return dict(nb=ch["nb"], ch=ch, V=V, P=P, mo=mo, l1=-mB["I"] / (mp.mpf(9) / 4), kR=kR, secs=time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    out = []

    def w(s):
        out.append(s)
        print(s, flush=True)
    w("N2 run 6: E_L2's one-body-current cross term at first order in the e-e interaction, 2^3S. Exploratory (D-007);")
    w("ESTIMATE. Units: m alpha^2 (Z alpha)^5 (Z^5 coefficient), RBL22's beta_L convention (Z-scaled k, theta(k - 1)).")
    a1 = angular_a1()
    a1m = mp.mpf(1) / 3
    w(f"(i) a_1 (SymPy) = {a1}; source phi' = d/dr[p^2 R] against 2(eps + 1/r)R' - 2R/r^2: max diff {mp.nstr(check_source(), 3)}")
    for s in ("1s", "2s"):
        w(f"    {s}: p p^2 source terms (c, r-power, exponent) = "
          + ", ".join(f"({mp.nstr(c, 8)}, {j}, {mp.nstr(a, 3)})" for (c, j, a) in SRC_P3[s]))
    Dq = d_target()
    Dx = d_exact()
    Dt = mp.mpf(sp.N(Dx, 45))
    w(f"(v) D_target = -2 int (d1 lap1 psi0)(d2 (1/r12)) psi0 = {Dx} (exact, SymPy) = {mp.nstr(Dt, 25)};"
      f" quadrature {mp.nstr(Dq, 22)} (diff {mp.nstr(abs(Dq - Dt), 2)})")
    grid = [(-2, 8, 3), (-2, 8, 4)] if args.quick else [(-2, 8, 3), (-2, 12, 3), (-2, 8, 4), (-2, 10, 4), (-2, 12, 4)]
    res = []
    w("")
    w("A. Pseudo-state moments and the method-(I) finite part, by basis:")
    for (kmin, kmax, sub) in grid:
        r = compute(kmin, kmax, sub, a1m)
        res.append(((kmin, kmax, sub), r))
        mo, ch = r["mo"], r["ch"]
        w(f"basis zeta = 2^(k/{sub}), k/{sub} in [{kmin}, {kmax}] ({r['nb']} functions; {r['secs']:.0f} s):")
        w(f"   (ii) direct vs Galerkin weights of p p^2: max rel. diff {mp.nstr(ch['gal_err'], 3)};"
          f" R' source norm error {mp.nstr(ch['normerr'], 3)}; degenerate 2p states {ch['ndeg']},"
          f" |<2p|p|2s>| = {mp.nstr(ch['ydeg'], 3)}, largest doubly degenerate vertex coefficient {mp.nstr(mo['degc'], 3)}")
        w(f"   A = {mp.nstr(mo['A'], 14)} (pwf_L {mp.nstr(mo['Al'], 10)}, pwf_R {mp.nstr(mo['Ar'], 10)});"
          f" pseudo-state D = {mp.nstr(mo['D'], 12)} (vertex {mp.nstr(mo['Dv'], 10)}, pwf_L {mp.nstr(mo['Dl'], 10)},"
          f" pwf_R {mp.nstr(mo['Dr'], 10)}); D_target {mp.nstr(Dt, 12)}, diff {mp.nstr(mo['D'] - Dt, 3)}")
        w(f"   method (I): E = (2/(3 pi)) I = {mp.nstr(2 / (3 * mp.pi) * mo['I'], 12)} (vertex"
          f" {mp.nstr(2 / (3 * mp.pi) * mo['Iv'], 9)}, pwf_L {mp.nstr(2 / (3 * mp.pi) * mo['Il'], 9)},"
          f" pwf_R {mp.nstr(2 / (3 * mp.pi) * mo['Ir'], 9)})")
        w(f"   (iii) alpha^5 analogue l1_cross = {mp.nstr(r['l1'], 13)} (run 1: 1.711041519e-4)")
    w("")
    w("B. k R(k) = k [k P - A] at fixed k (Z-scaled photon energy), by basis:")
    w("   k      " + "".join(f"{str(b):>22}" for (b, _) in res))
    for i, k in enumerate(KGRID):
        w(f"   {int(k):5d} " + "".join(f"{mp.nstr(r['kR'][i], 12):>22}" for (_, r) in res))
    w("")
    w("C. Large-k fits of k R(k) (free D; then D fixed to D_target):")
    fits = []
    for (b, r) in res:
        for (j0, j1) in ((5, 9), (6, 10), (4, 9)):
            ks, vs = KGRID[j0:j1 + 1], r["kR"][j0:j1 + 1]
            for form in ("E", "EE", "CE"):
                f = l3f.fit(ks, vs, form)
                w(f"   basis {b}, k = 2^{j0}..2^{j1}, free D, form {form}: D = {mp.nstr(f['D'], 9)} (target {mp.nstr(Dt, 9)}),"
                  f" C = {mp.nstr(f['C'], 4)}, E = {mp.nstr(f['E'], 6)}, E2 = {mp.nstr(f['E2'], 4)}, resid {mp.nstr(f['resid'], 2)}")
            for form in ("E", "EE"):
                f = l3f.fit(ks, vs, form, Dfix=Dt)
                fits.append((b, (j0, j1), form, f))
                w(f"   basis {b}, k = 2^{j0}..2^{j1}, D fixed, form {form}: E = {mp.nstr(f['E'], 6)},"
                  f" E2 = {mp.nstr(f['E2'], 4)}, resid {mp.nstr(f['resid'], 2)}")
    w("")
    w("D. Method (II): E_L2,1b,cross = (2/(3 pi)) [int_0^K R dk - D ln K + int_K^inf (R - D/k) dk], D = D_target,")
    w("   R below K from the pseudo-states (exact integral), the tail from the fitted E/k^(3/2) + E2/k^2:")
    vals = []
    for (b, win, form, f) in fits:
        r = dict(res)[b]
        for jK in (7, 8, 9):
            K = KGRID[jK]
            I = intR1(r["V"], r["P"], K) - Dt * mp.log(K) + 2 * f["E"] / mp.sqrt(K) + f["E2"] / K
            vals.append((b, win, form, int(K), 2 / (3 * mp.pi) * I))
    for (b, win, form, K, e) in vals:
        w(f"   basis {b}, fit window 2^{win[0]}..2^{win[1]}, form {form}, K = {K}: E_L2,1b,cross = {mp.nstr(e, 9)}")
    es = [v[4] for v in vals]
    eI = [2 / (3 * mp.pi) * r["mo"]["I"] for (_, r) in res]
    cen = eI[-1]
    chg = abs(eI[-1] - eI[-2])
    spread = max(abs(x - cen) for x in es)
    u = max(2 * chg, spread)
    w("")
    w(f"E. Result (ESTIMATE): E_L2,1b,cross = {mp.nstr(cen, 7)} (method I, largest basis {res[-1][0]}: its pseudo-state D"
      f" equals D_target to {mp.nstr(abs(res[-1][1]['mo']['D'] - Dt), 2)}). Method (I) over the bases: "
      + ", ".join(mp.nstr(x, 9) for x in eI) + f"; twice the change between the two largest bases {mp.nstr(2 * chg, 2)}.")
    w(f"   Method (II) (fixed-k, D = D_target, fitted tail): all {len(es)} variants span {mp.nstr(min(es), 7)} .. {mp.nstr(max(es), 7)};"
      f" the largest deviation from the central value is {mp.nstr(spread, 2)} (the form without E2 fits worse and sets it).")
    w(f"   u = max(twice the basis change, spread between methods) = {mp.nstr(u, 2)}.")
    text = "\n".join(out) + "\n"
    if not args.quick:
        (HERE / "n2_l2a_cross_output.txt").write_text(text)


if __name__ == "__main__":
    main()
