"""Task X1, step 4: assemble the three-body contact term and compare with PYP20 (exploratory, D-001).

Inputs are the committed outputs of steps 1-3 (each regenerated and checked by its own test):
  low_energy_output.txt  (E_L2 + E_L3, the low-energy part H_L)
  middle_e1_output.txt   (H_1, middle-energy triple retardation)
  middle_e4_output.txt   (H_4, middle-energy single seagull with retardation)
These are the only parts with b1, b2 structures (NOTES.md section 2; section 5d gives the
structural argument why the other middle-energy diagrams and E_H have none).

Steps, all in code:
 1. Sum b1 and b2 over the parts, with L = ln Lambda_eps = 1/eps + 2 ln[alpha^-2] - 2 ln(2 lambda)
    (PYP20 line 286 / the v2 erratum normalization, reproduced in step 1). The 1/eps poles must cancel.
 2. Compare the b1, b2 totals with PYP20's momentum-space total H_exch^(7) (lines 1726-1733).
 3. Contact combination c(q) = b1 + b2/3: the coefficient of [p2^i,[-Z/r2,p2^i]] / q^2 = 4 pi Z
    delta^3(r2) / q^2 (trace part of d^i d^j V in d = 3: delta^ij/3 * laplacian V).
 4. Fourier transform in d = 3 from the d-dimensional master formula
    int d^dq/(2pi)^d q^m e^{iq.r} = 2^m pi^(-d/2) Gamma((d+m)/2) / Gamma(-m/2) r^(-d-m)
    (standard; PYP20 line 1797 prints the same formula): 1/q^2 -> 1/(4 pi r) and
    ln q / q^2 -> d/dm at m = -2, divided by ... (computed below).
 5. Atomic units: p -> alpha p, so ln q -> ln q + ln alpha (PYP20 line 1794), and the overall
    alpha^7 is pulled out.
 6. Write the result as (88/45) Z delta^3(r2)/r (K + ln(2 lambda) + ln alpha + gamma + ln r) and
    compare K with PYP20's -193/165 (eq:H7exch, lines 1937-1939).

Run: python3 assemble.py  (a few seconds) -> assemble_output.txt
"""

import pathlib
import re

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent

eps = sp.Symbol("eps")
lnq, lnA, ln2lam = sp.symbols("lnq lnA ln2lam")  # ln q, ln[alpha^-2], ln(2 lambda)
L = sp.Symbol("lnLambda_eps")
r, lnr, lnalpha = sp.symbols("r lnr lnalpha", positive=True)
EG = sp.EulerGamma

# PYP20 (arXiv:2004.12728v2), momentum-space total, lines 1726-1733, for comparison only
PYP20_TOTAL = {
    "b1": -sp.Rational(436, 225) - sp.Rational(32, 15) * lnA + sp.Rational(32, 15) * ln2lam
    - sp.Rational(32, 15) * lnq,
    "b2": -sp.Rational(236, 225) + sp.Rational(8, 15) * lnA - sp.Rational(8, 15) * ln2lam
    + sp.Rational(8, 15) * lnq,
    "b3": sp.Rational(26, 225) - sp.Rational(8, 15) * lnA + sp.Rational(8, 15) * ln2lam
    - sp.Rational(8, 5) * sp.log(2) - sp.Rational(8, 15) * lnq,
}
# eq:H7exch (lines 1937-1939): (88/45) Z delta^3(r1)/r (-193/165 + ln(2 lambda) + ln alpha + gamma + ln r)
PYP20_FINAL = {"coefficient": sp.Rational(88, 45), "constant": -sp.Rational(193, 165)}

_LOCALS = {"epsilon": eps, "eps": eps, "lnq": lnq, "lnLambda_eps": L, "log": sp.log, "pi": sp.pi}


def _parse(text):
    return sp.sympify(text.strip(), locals=_LOCALS)


def read_parts():
    """{part: {b1, b2, b3}} from the committed step outputs."""
    parts = {}
    low = (HERE / "low_energy_output.txt").read_text().splitlines()
    i = next(j for j, ln in enumerate(low) if ln.startswith("Sum E_L2 + E_L3"))
    parts["H_L (step 1)"] = {}
    for ln in low[i + 1:i + 4]:
        m = re.match(r"\s*(b[123]): derived (.*?)\s{3}PYP20", ln)
        parts["H_L (step 1)"][m.group(1)] = _parse(m.group(2))
    mid = (HERE / "middle_e1_output.txt").read_text().splitlines()
    parts["H_1 (step 2)"] = {}
    for ln in mid:
        m = re.match(r"\s*(b[123]): derived (.*)$", ln)
        if m:
            parts["H_1 (step 2)"][m.group(1)] = _parse(m.group(2))
    e4 = (HERE / "middle_e4_output.txt").read_text().splitlines()
    parts["H_4 (step 3)"] = {}
    for ln in e4:
        m = re.match(r"\s*(b[12]) = (.*)$", ln)
        if m:
            parts["H_4 (step 3)"][m.group(1)] = _parse(m.group(2))
        m = re.match(r"\s*b3 = 16 pi\^2 \* that = (.*?) = ", ln)
        if m:
            parts["H_4 (step 3)"]["b3"] = _parse(m.group(1))
    for p, v in parts.items():
        assert set(v) == {"b1", "b2", "b3"}, (p, v)
    return parts


def fourier_d3():
    """d = 3 Fourier transforms of q^-2 and ln q q^-2 from the master formula (in m)."""
    m = sp.Symbol("m")
    d = 3
    master = 2**m * sp.pi**sp.Rational(-d, 2) * sp.gamma((d + m) / 2) / sp.gamma(-m / 2) * r**(-d - m)
    ft_inv_q2 = sp.simplify(master.subs(m, -2))
    # q^m = q^-2 exp((m+2) ln q): d/dm at m = -2 brings down ln q
    ft_lnq_q2 = sp.simplify(sp.diff(master, m).subs(m, -2))
    ft_lnq_q2 = sp.simplify(sp.expand_log(ft_lnq_q2, force=True).subs(sp.log(r), lnr))
    return ft_inv_q2, ft_lnq_q2


def main(path=None):
    path = path or (HERE / "assemble_output.txt")
    lines = []
    out = lines.append
    out("Task X1, step 4: assembly of the three-body contact term (exploratory, D-001)")
    out("Units alpha^3/m^3; lnA = ln[alpha^-2], ln2lam = ln(2 lambda), lnq = ln q.")
    out("")
    parts = read_parts()
    Lsub = 1 / eps + 2 * lnA - 2 * ln2lam
    total = {}
    for p, v in parts.items():
        out(f"{p}:")
        for k in ("b1", "b2", "b3"):
            val = sp.expand(sp.expand_log(v[k].subs(L, Lsub), force=True))
            out(f"  {k}: {val}")
            total[k] = sp.expand(total.get(k, 0) + val)
    out("")
    out("Sum of the three parts:")
    for k in ("b1", "b2"):
        out(f"  {k}: {total[k]}   (1/eps pole: {total[k].coeff(eps, -1)})")
        diff = sp.simplify(total[k] - PYP20_TOTAL[k])
        out(f"      PYP20 total (lines 1730-1733): {PYP20_TOTAL[k]}; difference {diff}")
    out(f"  b3 (partial: the Schrodinger-equation rewrite of PYP20 lines 1699-1713, which also")
    out(f"      feeds b3, is not derived here): {total['b3']}")
    out(f"      PYP20 total b3 (lines 1726-1729), for reference: {PYP20_TOTAL['b3']}")
    out("")
    contact = sp.expand(total["b1"] + total["b2"] / 3)
    out(f"Contact combination c(q) = b1 + b2/3 = {contact}")
    pole = contact.coeff(eps, -1)
    out(f"  1/eps pole: {pole}  (cancels: {pole == 0})")
    B = contact.coeff(lnq, 1)
    A = sp.expand(contact - B * lnq)
    out(f"  c(q) = A + B ln q with A = {A}, B = {B}")
    out("")
    ft0, ft1 = fourier_d3()
    out(f"Fourier transforms (d = 3): 1/q^2 -> {ft0};  ln q/q^2 -> {ft1}")
    # operator: (alpha^3/m^3) c(q) [p2^i,[-Z/r2,p2^i]]/q^2 = (alpha^3/m^3) 4 pi Z delta^3(r2) c(q)/q^2
    coord = sp.expand(4 * sp.pi * (A * ft0 + B * ft1) * r)  # coefficient of Z delta^3(r2)/r
    out(f"Coordinate space (natural units): (alpha^3/m^3) Z delta^3(r2)/r * [{coord}]")
    # atomic units: r_nat = r_au / alpha (p -> alpha p), ln[alpha^-2] = -2 ln alpha
    coord_au = sp.expand(coord.subs({lnr: lnr - lnalpha, lnA: -2 * lnalpha}))
    out(f"Atomic units (alpha^7 m pulled out): Z delta^3(r2)/r * [{coord_au}]")
    coef = coord_au.coeff(lnr, 1)
    const = sp.simplify((coord_au - coef * (lnr + lnalpha + ln2lam + EG)) / coef)
    rest = sp.simplify(coord_au - coef * (const + ln2lam + lnalpha + EG + lnr))
    out(f"  = {coef} * Z delta^3(r2)/r * ({const} + ln(2 lambda) + ln alpha + gamma + ln r)"
        f"   [remainder {rest}]")
    out(f"PYP20 eq:H7exch (lines 1937-1939): {PYP20_FINAL['coefficient']} * Z delta^3(r1)/r * "
        f"({PYP20_FINAL['constant']} + ln(2 lambda) + ln alpha + gamma + ln r) + (1<->2)")
    out(f"  coefficient difference: {sp.simplify(coef - PYP20_FINAL['coefficient'])}; "
        f"constant difference: {sp.simplify(const - PYP20_FINAL['constant'])}")
    text = "\n".join(lines) + "\n"
    pathlib.Path(path).write_text(text)
    print(text, end="")
    return {"total": total, "contact": contact, "coefficient": coef, "constant": const,
            "remainder": rest}


if __name__ == "__main__":
    main()
