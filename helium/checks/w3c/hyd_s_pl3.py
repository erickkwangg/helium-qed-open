"""W3c run 19: the subtracted P_L3(k) of any hydrogen-like s state (one electron), and its large-k D3 against YPP18
appendix C's final D3 read for one electron (arXiv:1808.00806v3, source lines 1105 to 1123).

Why: on 1s, E = -Z^2/2, so the 1s rows (NOTES.md section 6) test only one combination, -(1/2) a + b, of the formula's
coefficients a of E 4 pi Z delta and b of Z^2 4 pi Z delta, not each. On 2s (E = -Z^2/8) they enter differently. Helium 2³S
reduces to 1s2s when the e-e interaction is switched off, so the printed D3 must hold for 2s as well.

The code generalizes hyd_pl3.py (1s only) to phi = f(r), any s state given as sum c r^m e^(-beta r), normalized to 1.
Each step is SymPy or exact sums; R(k) is formed in mpmath. With X = T+ phi, Y = W+ phi, v = p phi (as in hyd_pl3):
    T+^ij phi = -i (f'/r) (x^i x^j)^(2),   W+^a phi = -i f' r x^a,   p^a phi = -i (f'/r) x^a,
and for g(r) S(x), S a solid harmonic of degree l, (H - E)(g S) = [-(1/2)(g'' + 2(l+1) g'/r) - Z g/r - E g] S.
On the basis S e^(-zeta r) (S = x y for l = 2, x for l = 1; the sums over components are 10 and 3 times these, the
angular integrals 4 pi/15 and 4 pi/3):
    R(k) = 3 <AX|G|AX> - 2 <AY|G|Av> = -8 pi c^T M2(k)^-1 c + 8 pi d^T M1(k)^-1 e,   A = E - H, G = (E - H - k)^-1,
    c_n = Int r^6 e^(-zeta_n r) a_X dr,  d_n, e_n = Int r^4 e^(-zeta_n r) a_Y, a_v dr  (a = radial part of A acting),
    M_l(k) = H_l + (k - E) S_l with S_l, H_l the radial matrices of hyd_pl3.build.
P_L3(k) = F3 + R(k)/10 (G3 = 0 for one electron), and k R/10 = A3 + B3/sqrt k + C3 ln k/k + D3/k + ... with, for an s
eigenstate, A3 = -(4/5)<(E - V)^2> - 2 pi Z <delta> (section 6), B3 = 2 sqrt 2 Z^2 <4 pi delta>, C3 = -2 Z^3 <4 pi delta>.
The printed D3 read for one electron, with the p 4 pi Z delta p term projected out (zero on s states, section 6):
    D3 = (1/5) < -20 X1 + (7E/2 - 83 Z^2/4 + 10 Z^2 ln 2) 4 pi Z delta(r) >,
    <X1> = Z^2 E <r^-2> + Z^3 <r^-3>_reg - (Z^2/2) <f'^2 r^-2>,  <r^-3>_reg = lim_a [<theta(r - a) r^-3> + 4 pi <delta> (gamma + ln a)].
Checks: on 1s the code reproduces hyd_pl3.Rows on the same ladder (R(k) to 1e-59, R(0) = -5 Z^2 as there) and its D3
fits. On 2s, 2p is degenerate with 2s, so M1(k) is nearly singular as k -> 0; only k >= 10^2.5 is used.

Later in run 19 (own_d3_parts, own_d3_table): psi's own D3 in finite-part form, the template for two electrons (as
hyd_own_d.py was for P_L2's D): D3 = (1/10) FP[3 <a_X|(H - E)|a_X> - 2 <(H - E) a_Y|a_v>] + kappa Lam over r > eps, Lam
the coefficient of ln eps. On 1s, 2s and 3s Lam = -2 C3 exactly; kappa fixed on 1s is 4/5 + (1/2) ln 2 - gamma, and the
form then gives the printed D3 exactly on 2s and 3s (SymPy). With H - E on a_v instead it misses them (by 3/16 and
16/243); the ordering was chosen on 2s, so 3s is the independent check. own_constants adds psi's own B3 = (5 sqrt 2/7) P1
(P1 the 1/eps coefficient of the same pairing; 5 sqrt 2/7 fixed on 1s, exact on 2s and 3s) and C3 = -Lam/2. On the
trial functions e^(-zeta r) (zeta = 0.9, 1.1, 1.2, Z = 1; not eigenstates; E = <H>) the rows' D3, fitted with these A3,
B3, C3, meets the form's D3 to 4e-6 to 3e-5, as the exact 1s state does.

Every row is an estimate on a finite basis (mpmath, DPS digits); the D3 fit is a reading of the rows, as in hyd_pl3.fit_d3.

Run:  python helium/checks/w3c/hyd_s_pl3.py      (hyd_s_pl3_output.txt)
      python helium/checks/w3c/hyd_s_pl3.py split   (dD3(2s)/da for a misprinted split that keeps 1s)
      python helium/checks/w3c/hyd_s_pl3.py own     (psi's own D3 from finite parts, kappa fixed on 1s; 2s and 3s)
      python helium/checks/w3c/hyd_s_pl3.py rows 3s [n,z0,g ...]   (the 3s rows' D3; default ladders n = 72, 96)
      python helium/checks/w3c/hyd_s_pl3.py trial NAME ...   (psi's own constants; for t1s:ZETA also the rows' D3, n = 96)
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import hyd_pl3  # noqa: E402

DPS = 60
r = sp.symbols("r", positive=True)


def state(name, Z):
    """(f(r), E) for a normalized hydrogen-like s state, exact SymPy."""
    Z = sp.Integer(Z)
    if name == "1s":
        return sp.sqrt(Z ** 3 / sp.pi) * sp.exp(-Z * r), -Z ** 2 / 2
    if name == "2s":
        return sp.sqrt(Z ** 3 / (8 * sp.pi)) * (1 - Z * r / 2) * sp.exp(-Z * r / 2), -Z ** 2 / 8
    if name.startswith("t1s:"):                       # a trial function e^(-zeta r), not an eigenstate; E = <H>
        zeta = sp.nsimplify(name[4:])
        return sp.sqrt(zeta ** 3 / sp.pi) * sp.exp(-zeta * r), zeta ** 2 / 2 - Z * zeta
    if name == "3s":
        return (sp.sqrt(Z ** 3 / (27 * sp.pi)) * (1 - 2 * Z * r / 3 + 2 * Z ** 2 * r ** 2 / 27) * sp.exp(-Z * r / 3),
                -Z ** 2 / 18)
    raise ValueError(name)


def _H_minus_E(g, l, Z, E):
    return -(sp.diff(g, r, 2) + 2 * (l + 1) * sp.diff(g, r) / r) / 2 - Z * g / r - E * g


def sources(name, Z):
    """Radial parts (times -i) of A X, A Y, A v, as dicts {(m, beta): coeff} of terms coeff r^m e^(-beta r)."""
    f, E = state(name, Z)
    fp = sp.diff(f, r)
    out = {}
    for key, u, l in (("X", -fp / r, 2), ("Y", -fp * r, 1), ("v", -fp / r, 1)):
        a = sp.expand(-_H_minus_E(u, l, sp.Integer(Z), E))
        out[key] = _terms(a)
    return out, E


def _terms(expr):
    """expr = sum coeff r^m exp(-beta r) -> {(m, beta): coeff} (exact)."""
    res = {}
    for t in sp.Add.make_args(sp.expand(expr)):
        coeff, m, beta = sp.Integer(1), sp.Integer(0), sp.Integer(0)
        for fac in sp.Mul.make_args(t):
            if fac.func == sp.exp:
                beta += -sp.expand(fac.args[0] / r)
            elif fac == r:
                m += 1
            elif fac.is_Pow and fac.base == r:
                m += fac.exp
            else:
                coeff *= fac
        key = (int(m), sp.nsimplify(beta))
        res[key] = res.get(key, 0) + coeff
    return {k: sp.simplify(v) for k, v in res.items() if sp.simplify(v) != 0}


def _vec(terms, zetas, power):
    """Int_0^inf r^power e^(-zeta r) a(r) dr for each zeta (mpf)."""
    out = []
    for z in zetas:
        tot = mp.mpf(0)
        for (m, beta), c in terms.items():
            n = power + m
            if n < 0:
                raise ValueError("divergent source integral")
            tot += mp.mpf(sp.N(c, DPS + 10)) * mp.factorial(n) / (z + mp.mpf(sp.N(beta, DPS + 10))) ** (n + 1)
        out.append(tot)
    return mp.matrix(out)


class SRows:
    def __init__(self, name, Z, lad):
        mp.mp.dps = DPS
        self.Z = mp.mpf(Z)
        n, z0, g = lad
        zetas = [q * self.Z for q in hyd_pl3.ladder(n, z0, g)]
        self.mats, _ = hyd_pl3.build(zetas, self.Z)
        src, E = sources(name, Z)
        self.E = mp.mpf(sp.N(E, DPS + 10))
        self.c = _vec(src["X"], zetas, 6)
        self.d = _vec(src["Y"], zetas, 4)
        self.e = _vec(src["v"], zetas, 4)

    def _m(self, l, k):
        H1, S1, H2, S2 = self.mats
        H, S = (H1, S1) if l == 1 else (H2, S2)
        return H + (mp.mpf(k) - self.E) * S

    def R(self, k):
        x2 = mp.lu_solve(self._m(2, k), self.c)
        x1 = mp.lu_solve(self._m(1, k), self.e)
        return -8 * mp.pi * hyd_pl3._dot(self.c, x2) + 8 * mp.pi * hyd_pl3._dot(self.d, x1)


def _moment(expr, power):
    """Int_0^inf r^power expr dr for expr = sum c r^m e^(-beta r) (exact; every term must converge)."""
    tot = 0
    for (m, beta), c in _terms(expr).items():
        n = m + power
        if n < 0:
            raise ValueError("divergent moment")
        tot += c * sp.factorial(n) / beta ** (n + 1)
    return sp.simplify(tot)


def constants(name, Z):
    """Exact A3, B3, C3 and the printed one-electron D3 (projected) of an s state, and its parts (SymPy, by explicit
    sums over the terms c r^m e^(-beta r) of 4 pi f^2 and 4 pi f'^2)."""
    f, E = state(name, Z)
    Zs = sp.Integer(Z)
    rho = sp.expand(4 * sp.pi * f ** 2)                             # radial density: <g> = Int r^2 rho g dr
    d4 = sp.simplify(4 * sp.pi * (f.subs(r, 0)) ** 2)               # <4 pi delta>
    ev = lambda power: _moment(rho, 2 + power)                       # <r^power>
    E_V2 = sp.simplify(E ** 2 * ev(0) + 2 * E * Zs * ev(-1) + Zs ** 2 * ev(-2))   # <(E + Z/r)^2>
    A3 = -sp.Rational(4, 5) * E_V2 - 2 * sp.pi * Zs * d4 / (4 * sp.pi)
    B3 = 2 * sp.sqrt(2) * Zs ** 2 * d4
    C3 = -2 * Zs ** 3 * d4
    # <r^-3>_reg: the r^0 terms c e^(-beta r) of rho give -c ln beta (E1(beta a) = -gamma - ln(beta a) + O(a)), the
    # others Int r^(m-1) e^(-beta r) dr
    inv_r3 = 0
    for (m, beta), c in _terms(rho).items():
        inv_r3 += -c * sp.log(beta) if m == 0 else c * sp.factorial(m - 1) / beta ** m
    fp = sp.diff(f, r)
    grad2_r2 = _moment(sp.expand(4 * sp.pi * fp ** 2), 0)          # <f'^2 / r^2>
    X1 = Zs ** 2 * E * ev(-2) + Zs ** 3 * inv_r3 - Zs ** 2 / 2 * grad2_r2
    eterm = sp.Rational(7, 2) * E * Zs * d4
    zterm = (-sp.Rational(83, 4) * Zs ** 2 + 10 * Zs ** 2 * sp.log(2)) * Zs * d4
    D3 = sp.Rational(1, 5) * (-20 * X1 + eterm + zterm)
    return {"E": E, "d4": d4, "A3": sp.simplify(A3), "B3": sp.simplify(B3), "C3": sp.simplify(C3),
            "<(E-V)^2>": E_V2, "<r^-3>_reg": sp.simplify(inv_r3), "X1": sp.simplify(sp.expand_log(X1, force=True)),
            "D3": sp.simplify(sp.expand_log(D3, force=True)),
            "D3_E_part": sp.simplify(eterm / 5), "D3_Z2_part": sp.simplify(sp.expand_log(zterm / 5, force=True))}


def fp_int(expr):
    """Hadamard finite part of Int_eps^inf expr dr as eps -> 0 (powers of 1/eps and ln eps dropped), and the
    coefficient of ln eps, for expr = sum c r^m e^(-b r): for m = -n < 0 the finite part is
    (-b)^(n-1)/(n-1)! (H_(n-1) - gamma - ln b) and the ln eps coefficient -(-b)^(n-1)/(n-1)!."""
    fp, lncoef = 0, 0
    for (m, b), c in _terms(sp.expand(expr)).items():
        if m >= 0:
            fp += c * sp.factorial(m) / b ** (m + 1)
        else:
            n = -m
            fp += c * (-b) ** (n - 1) / sp.factorial(n - 1) * (sp.harmonic(n - 1) - sp.EulerGamma - sp.log(b))
            lncoef += -c * (-b) ** (n - 1) / sp.factorial(n - 1)
    return sp.simplify(fp), sp.simplify(lncoef)


def pole1(expr):
    """Coefficient of 1/eps in Int_eps^inf expr dr (expr = sum c r^m e^(-b r)): from the r^(-n) terms, n >= 2,
    c (-b)^(n-2)/(n-2)!."""
    tot = 0
    for (m, b), c in _terms(sp.expand(expr)).items():
        if m <= -2:
            n = -m
            tot += c * (-b) ** (n - 2) / sp.factorial(n - 2)
    return sp.simplify(tot)


def own_constants(name, Z=1):
    """psi's own A3 (convergent norms), C3 = -Lam/2 and B3 = c_B P1 (P1 the 1/eps coefficient of the same finite-part
    pairing, c_B fixed on 1s by B3 = 8 sqrt 2 Z^5) and D3 = FP2 + kappa2 Lam2 (kappa2 fixed on 1s), for any s function."""
    def pieces(n):
        f, E = state(n, Z)
        Zs = sp.Integer(Z)
        L = lambda u, l: -(sp.diff(u, r, 2) + 2 * (l + 1) * sp.diff(u, r) / r) / 2 - Zs * u / r - E * u
        fp = sp.diff(f, r)
        aX, aY, av = -L(-fp / r, 2), -L(-fp * r, 1), -L(-fp / r, 1)
        eX = 8 * sp.pi / 3 * r ** 6 * aX * L(aX, 2)
        eY = 4 * sp.pi * r ** 4 * L(aY, 1) * av
        fX, lX = fp_int(eX)
        fY, lY = fp_int(eY)
        a3 = -(3 * fp_int(8 * sp.pi / 3 * r ** 6 * aX ** 2)[0] - 2 * fp_int(4 * sp.pi * r ** 4 * aY * av)[0]) / 10
        return {"A3": sp.simplify(a3), "FP2": sp.simplify((3 * fX - 2 * fY) / 10), "Lam2": sp.simplify((3 * lX - 2 * lY) / 10),
                "P1": sp.simplify((3 * pole1(eX) - 2 * pole1(eY)) / 10)}
    one = pieces("1s")
    Zs = sp.Integer(Z)
    cB = sp.simplify(8 * sp.sqrt(2) * Zs ** 5 / one["P1"])
    kappa = sp.Rational(4, 5) + sp.log(2) / 2 - sp.EulerGamma
    p = pieces(name)
    return {"A3": p["A3"], "B3": sp.simplify(cB * p["P1"]), "C3": sp.simplify(-p["Lam2"] / 2),
            "D3": sp.simplify(sp.expand_log(p["FP2"] + kappa * p["Lam2"], force=True)), "cB": cB, "P1": p["P1"]}


def own_d3_parts(name, Z=1):
    """The finite parts behind psi's own D3 of an s state (a reading to be tested, as hyd_own_d.py's for P_L2):
    with a_X = (E - H) X, a_Y, a_v as in SRows (radial parts, times -i) and L_l the radial H - E,
        FP1 = (1/10) FP [3 <a_X|(H - E)|a_X> - 2 <a_Y|(H - E)|a_v>],
        FP2 = (1/10) FP [3 <a_X|(H - E)|a_X> - 2 <(H - E) a_Y|a_v>]   (H - E on the less singular a_Y),
        Lam = (1/10) [3 (ln eps coefficient of the first) - 2 (that of the second)],
    over r > eps (angular sums 8 pi/3 for l = 2 and 4 pi for l = 1). Also A3 = -(3||a_X||^2 - 2<a_Y|a_v>)/10."""
    f, E = state(name, Z)
    Zs = sp.Integer(Z)
    L = lambda u, l: -(sp.diff(u, r, 2) + 2 * (l + 1) * sp.diff(u, r) / r) / 2 - Zs * u / r - E * u
    fp = sp.diff(f, r)
    aX, aY, av = -L(-fp / r, 2), -L(-fp * r, 1), -L(-fp / r, 1)
    fX, lX = fp_int(8 * sp.pi / 3 * r ** 6 * aX * L(aX, 2))
    fY1, lY1 = fp_int(4 * sp.pi * r ** 4 * aY * L(av, 1))
    fY2, lY2 = fp_int(4 * sp.pi * r ** 4 * L(aY, 1) * av)
    a3 = -(3 * fp_int(8 * sp.pi / 3 * r ** 6 * aX ** 2)[0] - 2 * fp_int(4 * sp.pi * r ** 4 * aY * av)[0]) / 10
    return {"A3": sp.simplify(a3), "FP1": sp.simplify((3 * fX - 2 * fY1) / 10),
            "FP2": sp.simplify((3 * fX - 2 * fY2) / 10), "Lam1": sp.simplify((3 * lX - 2 * lY1) / 10),
            "Lam2": sp.simplify((3 * lX - 2 * lY2) / 10)}


def own_d3_table(Z=1):
    """kappa fixed on 1s (D3(1s) = Z^6 (-10 + 24 ln 2 + 16 ln Z), section 6) for each ordering; predictions for 2s, 3s
    against the printed one-electron D3 (constants())."""
    parts = {n: own_d3_parts(n, Z) for n in ("1s", "2s", "3s")}
    d1 = sp.Integer(Z) ** 6 * (-10 + 24 * sp.log(2) + 16 * sp.log(Z))
    out = {"parts": parts}
    for o in ("1", "2"):
        kappa = sp.simplify((d1 - parts["1s"]["FP" + o]) / parts["1s"]["Lam" + o])
        out["kappa" + o] = kappa
        for n in ("2s", "3s"):
            out[f"pred{o}_{n}"] = sp.simplify(sp.expand_log(parts[n]["FP" + o] + kappa * parts[n]["Lam" + o], force=True))
    for n in ("1s", "2s", "3s"):
        out["printed_" + n] = constants(n, Z)["D3"]
        out["C3_" + n] = constants(n, Z)["C3"]
    return out


def split_sensitivity(Z=1):
    """How the printed one-electron D3 of 2s moves if the coefficient a of E 4 pi Z delta changes and the coefficient
    b of Z^2 4 pi Z delta changes with it so that 1s keeps its value (a E + b Z^2 fixed at E = -Z^2/2): dD3(2s)/da."""
    a = sp.symbols("a")
    Zs = sp.Integer(Z)
    b = -sp.Rational(83, 4) + (a - sp.Rational(7, 2)) / 2          # keeps -a/2 + b, so 1s is unchanged
    out = {}
    for name in ("1s", "2s"):
        f, E = state(name, Z)
        d4 = 4 * sp.pi * (f.subs(r, 0)) ** 2
        out[name] = sp.diff(sp.Rational(1, 5) * (a * E + b * Zs ** 2) * Zs * d4, a)
    return out


def fit_d3(rows, ex, e_lo=12, e_hi=22, scale=1):
    """hyd_pl3.fit_d3's five-term least squares for D3 on k = 10^(e/4) Z^2 scale."""
    A3, B3, C3 = (mp.mpf(sp.N(ex[k], DPS + 10)) for k in ("A3", "B3", "C3"))
    M, b = [], []
    for e in range(e_lo, e_hi + 1):
        k = mp.mpf(10) ** (mp.mpf(e) / 4) * rows.Z ** 2 * scale
        L = mp.log(k)
        rem = (k * rows.R(k) / 10 - A3 - B3 / mp.sqrt(k)) * k
        M.append([1, L / mp.sqrt(k), 1 / mp.sqrt(k), L / k, 1 / k])
        b.append(rem - C3 * L)
    return mp.qr_solve(mp.matrix(M), mp.matrix(b))[0][0]


def main():
    mp.mp.dps = DPS
    print("1s against hyd_pl3.Rows (Z = 1, ladder n = 48): R(k)")
    lad = hyd_pl3.LADDERS[0]
    old, new = hyd_pl3.Rows(1, lad), SRows("1s", 1, lad)
    for k in ("0", "3", "300", "30000"):
        print(f"  k {k:>6s}  hyd_pl3 {mp.nstr(old.R(mp.mpf(k)), 20)}   general {mp.nstr(new.R(mp.mpf(k)), 20)}   "
              f"difference {mp.nstr(new.R(mp.mpf(k)) - old.R(mp.mpf(k)), 3)}", flush=True)
    for name in ("1s", "2s"):
        ex = constants(name, 1)
        print(f"\n{name}, Z = 1: " + ", ".join(f"{k} = {v} = {mp.nstr(mp.mpf(sp.N(v, 30)), 12)}"
                                             for k, v in ex.items()), flush=True)
        for lad in hyd_pl3.LADDERS:
            rows = SRows(name, 1, lad)
            fits = [fit_d3(rows, ex, lo, hi) for lo, hi in ((12, 22), (14, 24), (10, 20))]
            print(f"  ladder n = {lad[0]}: kR/10 at k = 10^4, 10^6: {mp.nstr(mp.mpf(10)**4 * rows.R(mp.mpf(10)**4) / 10, 12)}, "
                  f"{mp.nstr(mp.mpf(10)**6 * rows.R(mp.mpf(10)**6) / 10, 12)} (A3 {mp.nstr(mp.mpf(sp.N(ex['A3'], 20)), 12)});  "
                  f"D3 fits (k 10^3 to 10^5.5, 10^3.5 to 10^6, 10^2.5 to 10^5): " + ", ".join(mp.nstr(x, 10) for x in fits),
                  flush=True)
        print(f"  printed D3 (projected) {mp.nstr(mp.mpf(sp.N(ex['D3'], 30)), 12)}", flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "own":
        t = own_d3_table(1)
        for n, p in t["parts"].items():
            print(n, ", ".join(f"{k} = {v}" for k, v in p.items()), f", C3 = {t['C3_' + n]}", flush=True)
        for o in ("1", "2"):
            print(f"ordering {o}: kappa (fixed on 1s) = {t['kappa' + o]}; " + "; ".join(
                f"{n}: predicted {t[f'pred{o}_{n}']} = {sp.N(t[f'pred{o}_{n}'], 12)}, printed {t['printed_' + n]} = "
                f"{sp.N(t['printed_' + n], 12)}" for n in ("2s", "3s")), flush=True)
    elif len(sys.argv) > 1 and sys.argv[1] == "rows":
        name = sys.argv[2]
        ex = constants(name, 1)
        print(f"{name}, Z = 1: printed D3 (projected) {ex['D3']} = {sp.N(ex['D3'], 12)}; A3 {ex['A3']}, B3 {ex['B3']}, "
              f"C3 {ex['C3']}", flush=True)
        for lad in [tuple(x.split(",")) for x in sys.argv[3:]] or hyd_pl3.LADDERS[1:]:
            lad = (int(lad[0]), lad[1], lad[2])
            rows = SRows(name, 1, lad)
            fits = [fit_d3(rows, ex, lo, hi) for lo, hi in ((12, 22), (14, 24), (10, 20))]
            print(f"  ladder {lad}: D3 fits (k 10^3 to 10^5.5, 10^3.5 to 10^6, 10^2.5 to 10^5): "
                  + ", ".join(mp.nstr(x, 10) for x in fits), flush=True)
    elif len(sys.argv) > 1 and sys.argv[1] == "trial":
        for name in sys.argv[2:]:
            oc = own_constants(name, 1)
            print(f"{name}: psi's own " + ", ".join(f"{k} = {v} = {sp.N(v, 12)}" for k, v in oc.items()), flush=True)
            if not name.startswith("t"):
                continue
            rows = SRows(name, 1, hyd_pl3.LADDERS[2])
            fits = [fit_d3(rows, oc, lo, hi) for lo, hi in ((12, 22), (14, 24))]
            print(f"  ladder {hyd_pl3.LADDERS[2]}: D3 fits with psi's own A3, B3, C3 (k 10^3 to 10^5.5, 10^3.5 to 10^6): "
                  + ", ".join(mp.nstr(x, 10) for x in fits) + f";  the form's D3 {sp.N(oc['D3'], 12)}", flush=True)
    elif len(sys.argv) > 1 and sys.argv[1] == "split":
        sens = split_sensitivity(1)
        print("dD3/da with -a/2 + b fixed (a: coefficient of E 4 pi Z delta, b: of Z^2 4 pi Z delta), Z = 1: "
              + ", ".join(f"{k} {v}" for k, v in sens.items()))
    else:
        main()
