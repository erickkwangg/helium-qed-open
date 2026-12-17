"""R3c (blind checker), run 19: input (i) of NOTES.md 8k derived in SymPy (it was taken as given in derive_m5_recoil.py).

The T = (p1² + p2²)/2 part of δ_M H = P²/2 (PPY17, arXiv:1704.06902v4) turns H = T + V into H(x) = (1 + x) T + V, x = m/M.
Claim: with s = 1 + x and the dilation f_s(r) = f(r/s),
  (a) H(x) f_s = (1/s) (H f)_s, so E(x) = E/s and psi_x = psi_s (two electrons, Cartesian, checked on concrete functions);
  (b) <δ³(r_a)> scales as s⁻³; YP10's regularized <1/r³> (arXiv:1001.0406v2, eq. label `rcube`) scales as
      s⁻³ [<1/r³> + 4π ln s <δ³(r)>], so it scales purely as s⁻³ only where <δ³(r)> = 0 (the electron-electron term of a triplet);
  (c) YP10's Bethe logarithm (eq. label `bethe`: <Σp (H0 - E0) ln[2 (H0 - E0)] Σp> / (2π Z <Σδ³(r_c)>)) shifts by -ln s,
      i.e. by -1 per unit m/M: the momentum matrix elements scale as 1/s, the excitation energies as 1/s, and the denominator,
      which equals <Σp (H - E) Σp> for an eigenstate (the identity is checked here on hydrogen 1s), as s⁻³.
(b) and (c) give derive_m5_recoil.py's input (i): the cross term of H5 with T is -3 E5inf with ln k0 held fixed, and
δ_M ln k0 gets -1 from T.

check() returns a dict of booleans (all must be True) and the controls (each must be False).
Run from the repository root:  python helium/checks/r3c/derive_dilation.py
"""
import sympy as sp

s, x, Z, zeta, c0, c1, c2 = sp.symbols("s x Z zeta c0 c1 c2", positive=True)
r, a, eps = sp.symbols("r a epsilon", positive=True)
X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)


def _lap(f, coords):
    return sum(sp.diff(f, q, 2) for q in coords)


def check_hamiltonian_dilation():
    """(a): for concrete two-electron functions F (Cartesian), H(x) F_s - (1/s)(H F)_s = 0 with s = 1 + x."""
    x1, y1, z1, x2, y2, z2 = X
    r1 = sp.sqrt(x1**2 + y1**2 + z1**2)
    r2 = sp.sqrt(x2**2 + y2**2 + z2**2)
    r12 = sp.sqrt((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)
    al, be = sp.Rational(5, 2), sp.Rational(4, 5)
    funcs = [sp.exp(-al * r1 - be * r2) * r12, sp.exp(-al * r1 - be * r2) * r1 * r2**2 * (x1 * x2 + y1 * y2)]
    pt = {x1: sp.Rational(3, 7), y1: sp.Rational(-2, 5), z1: sp.Rational(1, 3), x2: sp.Rational(-1, 2),
          y2: sp.Rational(2, 3), z2: sp.Rational(5, 4)}
    sval = sp.Rational(11, 10)
    ok = True
    for F in funcs:
        V = lambda f: (-Z / r1 - Z / r2 + 1 / r12) * f  # noqa: E731
        T = lambda f: -(_lap(f, X[:3]) + _lap(f, X[3:])) / 2  # noqa: E731
        Fs = F.subs({q: q / s for q in X}, simultaneous=True)
        lhs = (1 + x) * T(Fs) + V(Fs)
        HF = T(F) + V(F)
        rhs = (HF.subs({q: q / s for q in X}, simultaneous=True)) / s
        d = (lhs - rhs).subs(x, s - 1).subs(pt).subs({s: sval, Z: 2})
        ok = ok and abs(sp.N(d, 40)) < sp.Float("1e-35")
    # control: without the factor (1 + x) on T the identity fails
    F = funcs[0]
    Fs = F.subs({q: q / s for q in X}, simultaneous=True)
    T = lambda f: -(_lap(f, X[:3]) + _lap(f, X[3:])) / 2  # noqa: E731
    V = lambda f: (-Z / r1 - Z / r2 + 1 / r12) * f  # noqa: E731
    bad = (T(Fs) + V(Fs) - ((T(F) + V(F)).subs({q: q / s for q in X}, simultaneous=True)) / s)
    bad = bad.subs(pt).subs({s: sval, Z: 2})
    control = abs(sp.N(bad, 40)) < sp.Float("1e-35")
    return ok, control


def _rcube(rho, zeta_rho):
    """YP10 `rcube` for a spherically symmetric density rho(r) = e^{-zeta_rho r} poly(r):
    lim_{a->0} [4π ∫_a^∞ rho/r dr + 4π (γ + ln a) rho(0)]. The integral is split as
    ∫_0^∞ [rho - rho(0) e^{-zeta_rho r}]/r dr (convergent) + rho(0) ∫_a^∞ e^{-zeta_rho r}/r dr, the last being
    rho(0) E1(zeta_rho a) exactly (t = zeta_rho r); SymPy's direct integral carries a spurious i π from its branch choice."""
    r0 = rho.subs(r, 0)
    smooth = sp.integrate(sp.expand((rho - r0 * sp.exp(-zeta_rho * r)) / r), (r, 0, sp.oo), conds="none")
    expr = 4 * sp.pi * (smooth + r0 * sp.expint(1, zeta_rho * a)) + 4 * sp.pi * (sp.EulerGamma + sp.log(a)) * r0
    return sp.simplify(sp.limit(expr, a, 0, "+"))


def check_contact_and_rcube_scaling():
    """(b): for normalized densities rho_s(r) = s⁻³ rho(r/s): rho_s(0) = s⁻³ rho(0); <1/r³>_s = s⁻³(<1/r³> + 4π ln s rho(0))."""
    rho = sp.exp(-zeta * r) * (c0 + c1 * r + c2 * r**2)
    rho_s = rho.subs(r, r / s) / s**3
    d_ok = sp.simplify(rho_s.subs(r, 0) - rho.subs(r, 0) / s**3) == 0
    R = _rcube(rho, zeta)
    Rs = _rcube(rho_s, zeta / s)
    rc_ok = sp.simplify(sp.expand_log(Rs - (R + 4 * sp.pi * sp.log(s) * rho.subs(r, 0)) / s**3, force=True)) == 0
    pure = sp.simplify(sp.expand_log(Rs - R / s**3, force=True)) == 0     # control: pure s⁻³ scaling fails when rho(0) != 0
    # hydrogen 1s, rho = Z³ e^{-2 Z r}/π: <1/r³> = -4 Z³ ln(2Z) (a value the code of NOTES.md 8l is tested against)
    h1s = _rcube(Z**3 * sp.exp(-2 * Z * r) / sp.pi, 2 * Z)
    h_ok = sp.simplify(sp.expand_log(h1s + 4 * Z**3 * sp.log(2 * Z), force=True)) == 0
    return d_ok and rc_ok and h_ok, pure


def check_bethe_shift():
    """(c): the ratio of YP10 `bethe` under the dilation, from its spectral form, and the pieces it needs."""
    # momentum matrix elements of dilated, normalized states: <f_s|d/dz|g_s> = (1/s) <f|d/dz|g> (hydrogen 1s and 2p_z)
    rr, th = sp.symbols("rr theta", positive=True)
    f = sp.exp(-rr) / sp.sqrt(sp.pi)
    g = rr * sp.cos(th) * sp.exp(-rr / 2) / sp.sqrt(32 * sp.pi)

    def dz(h):          # d/dz of h(rr, theta) in spherical coordinates
        return sp.cos(th) * sp.diff(h, rr) - sp.sin(th) / rr * sp.diff(h, th)

    def braket(u, v):
        return sp.integrate(sp.integrate(u * dz(v) * 2 * sp.pi * rr**2 * sp.sin(th), (th, 0, sp.pi)), (rr, 0, sp.oo))
    fs = f.subs(rr, rr / s) / s**sp.Rational(3, 2)
    gs = g.subs(rr, rr / s) / s**sp.Rational(3, 2)
    p_ok = sp.simplify(braket(fs, gs) - braket(f, g) / s) == 0
    # the denominator identity on hydrogen 1s (Z = 1): (H - E) ∂_i ψ = [H, ∂_i] ψ = -(∂_i V) ψ, so
    # <p (H - E) p> = Σ_i <∂_i ψ|(H - E)|∂_i ψ> = -∫ ψ ψ'(r) V'(r) d³r, which must equal 2π Z ψ(0)² = 2π Z <δ³(r)>
    psi1s = f
    direct = -sp.integrate(psi1s * sp.diff(psi1s, rr) * sp.diff(-1 / rr, rr) * 4 * sp.pi * rr**2, (rr, 0, sp.oo))
    den_ok = sp.simplify(direct - 2 * sp.pi * 1 * psi1s.subs(rr, 0)**2) == 0
    # the spectral form: ln k0 = Σ_n d_n² Δ_n ln(2 Δ_n) / Σ_n d_n² Δ_n; under the dilation Δ_n -> Δ_n/s, d_n -> d_n/s
    n = 4
    dd = sp.symbols(f"d0:{n}", positive=True)
    DD = sp.symbols(f"D0:{n}", positive=True)
    lk = lambda d, D: sum(di**2 * Di * sp.log(2 * Di) for di, Di in zip(d, D)) / sum(di**2 * Di for di, Di in zip(d, D))  # noqa: E731
    shift = sp.simplify(sp.expand_log(lk([q / s for q in dd], [q / s for q in DD]) - lk(dd, DD), force=True))
    shift_ok = sp.simplify(shift + sp.log(s)) == 0
    slope = sp.diff(-sp.log(1 + x), x).subs(x, 0)
    # control: if the momentum elements did not scale (d_n fixed), the ratio would still shift by -ln s (it is a ratio) ...
    ctrl_ratio = sp.simplify(sp.expand_log(lk(dd, [q / s for q in DD]) - lk(dd, DD), force=True) + sp.log(s)) == 0
    # ... but a denominator held at its undilated value (s⁻³ missing) would not give a pure shift:
    lk_bad = sum(di**2 * Di * sp.log(2 * Di) for di, Di in zip([q / s for q in dd], [q / s for q in DD])) / \
        sum(di**2 * Di for di, Di in zip(dd, DD))
    ctrl_den = sp.simplify(sp.expand_log(lk_bad - lk(dd, DD), force=True) + sp.log(s)) == 0
    return {"p elements scale 1/s": p_ok, "denominator identity on 1s": den_ok, "shift is -ln s": shift_ok,
            "slope at x=0 is -1": slope == -1}, {"ratio shift holds even with unscaled d_n (as it must)": ctrl_ratio,
                                                  "denominator not dilated": ctrl_den}


def check():
    ham, ham_ctrl = check_hamiltonian_dilation()
    cr, pure = check_contact_and_rcube_scaling()
    bethe, bethe_ctrl = check_bethe_shift()
    oks = {"(a) H(x) F_s = (H F)_s / s": ham, "(b) δ³ and <1/r³> scaling": cr}
    oks.update({"(c) " + k: v for k, v in bethe.items()})
    controls = {"(a) without (1 + x) on T": ham_ctrl, "(b) <1/r³> scales purely as s⁻³ with rho(0) != 0": pure,
                "(c) denominator not dilated": bethe_ctrl["denominator not dilated"]}
    return oks, controls, bethe_ctrl


if __name__ == "__main__":
    oks, controls, extra = check()
    print({"must be True": oks, "controls, must be False": controls, "note": extra})
