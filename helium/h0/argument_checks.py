"""Machine checks of the algebra in the H-0 argument (task R1, NOTES.md section 2).

CLAUDE.md allows no hand algebra, so each algebraic step that NOTES.md section 2
uses is checked here, in SymPy or in exact rational arithmetic. The theorems the
argument cites (Kato, HVZ, min-max) are not re-proved; only the algebra that
connects them to our certificate is.

1. Units. Teschl (GSM 99, 2009) writes the helium-like Hamiltonian as
   H⁽²⁾ = −Δ₁ − Δ₂ − γ_ne/|x₁| − γ_ne/|x₂| + γ_ee/|x₁ − x₂| (eqs. 11.6, 11.7) and
   finds σ_ess(H⁽²⁾) = [−γ_ne²/4, ∞) (eq. 11.19). Our hartree-unit operator
   H(Z) = −½Δ₁ − ½Δ₂ − Z/r₁ − Z/r₂ + 1/r₁₂ is ½ H⁽²⁾ with γ_ne = 2Z, γ_ee = 2,
   so σ_ess(H(Z)) = [−Z²/2, ∞).
2. Binding window of one trial function. With t, v, w, s its kinetic, nuclear,
   repulsion and overlap forms, the margin −Z²/2 − (t − Z v + w)/s equals
   −(s Z² − 2 v Z + 2 (t + w)) / (2 s), so it is positive exactly between the two
   roots Z_low < Z_high. certify.py uses Z_low to choose Z*; the certificate itself
   is checked directly, so this step is only a check of that choice.
3. Monotonicity in Z. For ψ_λ(r₁, r₂) = ψ(λ r₁, λ r₂), t/s scales by λ², v/s and
   w/s by λ. With Z = λ Z*:
       −Z²/2 − R_Z(ψ_λ) = λ² m* + λ (λ − 1) w/s,   m* = −Z*²/2 − R_{Z*}(ψ),
   which is positive for λ ≥ 1 when m* > 0 (w ≥ 0, since 1/r₁₂ > 0). So binding
   at Z* implies binding at every Z ≥ Z*.
4. The scaling law of step 3 holds for the exact integrals of S7–S9 as coded:
   for a small basis, exponents multiplied by λ and each coefficient by
   λ^(a+b+c) give exactly t/s → λ² t/s, v/s → λ v/s, w/s → λ w/s.

Usage: python helium/h0/argument_checks.py   (prints one line per check; exit 0 if all pass)
"""

import pathlib
import sys
from fractions import Fraction

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "wavefunctions"))

from integrals import to_fmpq  # noqa: E402
from rayleigh import build_components, rayleigh_quotient  # noqa: E402
from solver import Primitive, hylleraas_set  # noqa: E402

__all__ = ["check_units", "check_binding_window", "check_monotonicity_identity", "check_scaling_exact", "main"]


def check_units():
    """Step 1: 2 H(Z) has Teschl's form with γ_ne = 2Z, γ_ee = 2, and the threshold is −Z²/2."""
    Z = sp.symbols("Z", positive=True)
    lap1, lap2, inv_r1, inv_r2, inv_r12 = sp.symbols("Delta1 Delta2 inv_r1 inv_r2 inv_r12")
    ours = -sp.Rational(1, 2) * lap1 - sp.Rational(1, 2) * lap2 - Z * inv_r1 - Z * inv_r2 + inv_r12
    g_ne, g_ee = 2 * Z, 2
    teschl = -lap1 - lap2 - g_ne * inv_r1 - g_ne * inv_r2 + g_ee * inv_r12
    same_operator = sp.expand(2 * ours - teschl) == 0
    threshold = sp.simplify((-g_ne**2 / 4) / 2)  # σ_ess(H) = ½ σ_ess(H⁽²⁾)
    # Hydrogen-like ground state in Teschl's units (Theorem 10.9, n = 0): −γ²/4, γ = 2Z; halved for hartree.
    hydrogenic = sp.simplify((-(2 * Z) ** 2 / 4) / 2)
    return same_operator and threshold == -Z**2 / 2 and hydrogenic == -Z**2 / 2


def check_binding_window():
    """Step 2: margin(Z) = −(s Z² − 2 v Z + 2(t + w))/(2 s), with roots (v ∓ sqrt(v² − 2 s (t + w)))/s."""
    Z, t, v, w = sp.symbols("Z t v w", real=True)
    s = sp.symbols("s", positive=True)
    margin = -Z**2 / 2 - (t - Z * v + w) / s
    quadratic = s * Z**2 - 2 * v * Z + 2 * (t + w)
    same = sp.simplify(margin + quadratic / (2 * s)) == 0
    disc = v**2 - 2 * s * (t + w)
    z_low, z_high = (v - sp.sqrt(disc)) / s, (v + sp.sqrt(disc)) / s
    roots_ok = all(sp.simplify(sp.expand(quadratic.subs(Z, r))) == 0 for r in (z_low, z_high))
    # The leading coefficient −1/2 of margin in Z is negative, so margin > 0 strictly between the roots.
    leading = sp.Poly(sp.expand(margin * s), Z).LC() / s
    return same and roots_ok and sp.simplify(leading + sp.Rational(1, 2)) == 0


def check_monotonicity_identity():
    """Step 3: −Z²/2 − R_Z(ψ_λ) − [λ² m* + λ(λ − 1) w/s] = 0 for Z = λ Z*."""
    t, v, w, lam, z_star = sp.symbols("t v w lambda Zstar", real=True)
    s = sp.symbols("s", positive=True)
    m_star = -z_star**2 / 2 - (t - z_star * v + w) / s
    Z = lam * z_star
    t_l, v_l, w_l, s_l = lam**2 * t, lam * v, lam * w, s  # scaled forms, norm kept fixed
    lhs = -Z**2 / 2 - (t_l - Z * v_l + w_l) / s_l
    rhs = lam**2 * m_star + lam * (lam - 1) * w / s
    return sp.simplify(lhs - rhs) == 0


def _small_basis():
    return hylleraas_set(3, Fraction(19, 20), Fraction(3, 10), triplet=False) + hylleraas_set(
        2, Fraction(2), Fraction(2), triplet=False
    )


def _coefficients(n):
    # A fixed, unremarkable rational vector (no optimization needed for an identity check).
    return [Fraction((-1) ** k * (k % 7 + 1), k + 3) for k in range(n)]


def check_scaling_exact(lams=(Fraction(11, 10), Fraction(3, 2))):
    """Step 4: exact t, v, w, s of the scaled trial function obey the scaling law."""
    basis = _small_basis()
    coefficients = _coefficients(len(basis))
    base = rayleigh_quotient(build_components(basis, triplet=False), coefficients)
    results = []
    for lam in lams:
        lq = to_fmpq(lam)
        scaled_basis = [Primitive(f.a, f.b, f.c, f.alpha * lq, f.beta * lq) for f in basis]
        scaled_coefficients = [c * lam ** (f.a + f.b + f.c) for c, f in zip(coefficients, basis)]
        R = rayleigh_quotient(build_components(scaled_basis, triplet=False), scaled_coefficients)
        results.append(
            R.t / R.s == lq**2 * base.t / base.s
            and R.v / R.s == lq * base.v / base.s
            and R.w / R.s == lq * base.w / base.s
        )
    return all(results)


def main():
    checks = [
        ("1 units: H(Z) = ½ H⁽²⁾(γ_ne = 2Z, γ_ee = 2); threshold −Z²/2", check_units),
        ("2 binding window: margin = −(sZ² − 2vZ + 2(t+w))/(2s); roots", check_binding_window),
        ("3 monotonicity: −Z²/2 − R_Z(ψ_λ) = λ² m* + λ(λ−1) w/s at Z = λZ*", check_monotonicity_identity),
        ("4 scaling law holds exactly for the S7–S9 integrals (λ = 11/10, 3/2)", check_scaling_exact),
    ]
    ok = True
    for label, fn in checks:
        passed = bool(fn())
        ok = ok and passed
        print(f"{'PASS' if passed else 'FAIL'}  {label}")
    print("ALL CHECKS PASS" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
