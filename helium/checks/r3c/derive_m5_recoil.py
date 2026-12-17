"""R3c (blind checker), run 18: bookkeeping check of NOTES.md 8k in SymPy. Do YP10's mα⁵ recoil terms (arXiv:1001.0406v2, eq.
labels `E51`, `E511`, the next display, `Q`, `rcube`, `E5log`, `E5nlog`) and PPY17's (arXiv:1704.06902v4, H⁽⁵⁾ and δ_M H⁽⁵⁾ in the
display after eq. label `e42`) give the same E^(5,1) for a triplet state, term by term?

Symbols (expectation values of the infinite-mass state; a triplet, so every δ³(r_ab) term is zero):
    D = Σ_a <δ³(r_a)>,  A = Σ_a <P(1/r_a³)>,  R3 = <P(1/r³)> (electrons),  lk = ln k0,  la = ln α,  lZ = ln Z,
    lkM = YP10's ln(k0)_M per unit m/M (the change of ln k0 under p1.p2, appendix `be4`),
    CP = the cross term 2<H5 (E - H)'^-1 p1.p2> with ln k0 held fixed (in both papers' 𝓔₃ / PPY17's cross term).
Two inputs of my reading (NOTES.md 8k), which the check takes as given and does not prove:
    (i)  the T = (p1² + p2²)/2 part of δ_M H = P²/2 dilates the state: δ³ and P(1/r³) scale as s⁻³, so its cross term is
         -3 E5inf (ln k0 fixed), and it shifts ln k0 by -1 per unit m/M;
    (ii) PPY17's δ_M ln k0 is the change of ln k0 under all of δ_M H: -1 + lkM.
check() returns (equal, controls) where each control (no ln Z in Q-tilde; no -1 in δ_M ln k0; the opposite sign of the
T cross term) must make the two forms differ.

Run from the repository root:  python helium/checks/r3c/derive_m5_recoil.py
"""
import sympy as sp

Z, D, A, R3, lk, la, lZ, lkM, CP = sp.symbols("Z D A R3 lk la lZ lkM CP", real=True)


def e5_inf_ppy17():
    """PPY17's H⁽⁵⁾ for a triplet: Σ_a (19/30 + ln α⁻² - ln k0)(4Z/3) δ³(r_a) - (7/(6π)) P(1/r³)."""
    return (sp.Rational(19, 30) - 2 * la - lk) * sp.Rational(4, 3) * Z * D - sp.Rational(7, 6) / sp.pi * R3


def e5_inf_yp10(qtilde_lnZ=True):
    """YP10 `E5log` + `E5nlog` for a triplet, with Q-tilde_ab = <1/(4π r³)> + ln Z <δ³(r_ab)> (`Q`); δ³(r12) = 0."""
    log = sp.Rational(4, 3) * Z * (-2 * (lZ + la)) * D
    qee = R3 / (4 * sp.pi)               # the ln Z δ³(r12) part is zero for a triplet
    nlog = -sp.Rational(14, 3) * qee + (sp.Rational(19, 30) - (lk - 2 * lZ)) * sp.Rational(4, 3) * Z * D
    return log + nlog


def e51_ppy17(dm_lk_T=-1, sign_T=1):
    """2<H5 (E-H)'^-1 (T + p1.p2)> + <δ_M H5>, with ln k0 fixed in the cross term."""
    cross = sign_T * (-3) * e5_inf_ppy17() + CP
    dm_lk = dm_lk_T + lkM
    dmh5 = (sp.Rational(62, 3) - 2 * la - 8 * lk - 4 / Z * dm_lk) * Z ** 2 / 3 * D - sp.Rational(7, 6) * Z ** 2 / sp.pi * A
    return cross + dmh5


def e51_yp10(qtilde_lnZ=True):
    """𝓔₁ + 𝓔₂ + 𝓔₃ (YP10 `E51`, `E511` and the next display); 𝓔₃ = CP - (4Z/3) D lkM."""
    e1 = -3 * e5_inf_yp10() + sp.Rational(4, 3) * Z * D
    qa = A / (4 * sp.pi) + (lZ * D if qtilde_lnZ else 0)
    e2 = Z ** 2 * (-sp.Rational(2, 3) * (lZ + la) + sp.Rational(62, 9) - sp.Rational(8, 3) * (lk - 2 * lZ)) * D \
        - sp.Rational(14, 3) * Z ** 2 * qa
    e3 = CP - sp.Rational(4, 3) * Z * D * lkM
    return e1 + e2 + e3


def check():
    same_inf = sp.simplify(e5_inf_ppy17() - e5_inf_yp10()) == 0
    same = sp.simplify(e51_ppy17() - e51_yp10()) == 0
    controls = {
        "Q-tilde without ln Z": sp.simplify(e51_ppy17() - e51_yp10(qtilde_lnZ=False)) != 0,
        "delta_M ln k0 without -1": sp.simplify(e51_ppy17(dm_lk_T=0) - e51_yp10()) != 0,
        "T cross term with + sign": sp.simplify(e51_ppy17(sign_T=-1) - e51_yp10()) != 0,
    }
    return same_inf and same, controls


if __name__ == "__main__":
    ok, controls = check()
    print({"E5inf and E51 agree": ok, "controls fail as they must": controls})
