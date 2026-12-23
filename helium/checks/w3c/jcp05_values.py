"""W3c run 2: hydrogenic relativistic Bethe logarithms from JCP05, typed by the checker (blind to the lead's typing).

Source: U. D. Jentschura, A. Czarnecki, K. Pachucki, "Nonrelativistic QED approach to the Lamb shift",
Phys. Rev. A 72, 062102 (2005) (DOI 10.1103/PhysRevA.72.062102; the reference YPP18 = arXiv:1808.00806v3 cites as
`jentschura:05:sese`), read from arXiv:physics/0603123v1: e-print sha256 34edb8797464fe62..., one tar file
`0603123.tar` with the source `nrqed4.tex` (sha256 9004ca20a0632355...).

Table: TABLE I, `\\label{table1}` ("Detailed breakdown of the contributions to A_60(nS)"), source lines 1219 to 1250,
rows n = 1 and n = 2 (all seven columns). Typed by W3c run 2 (2026-12-23) from the LaTeX source. The lead's own typing
(task W3) has not been seen by this run; a script comparing the two typings is for after W3c's numbers are pushed
(the blind rule). Until then this transcription is unchecked (CLAUDE.md, "Sources").

Definitions (the paper's equations, by label): beta_1 (`defbeta1`) is the first-order change of the Bethe-logarithm
integral under the relativistic Hamiltonian H_R; beta_2 (`defbeta2`) the nonrelativistic quadrupole (retardation)
term; beta_3 (`defbeta3`) the relativistic correction to the current; L = beta_1 + beta_2 + beta_3 (`defcalL`);
A_60 = L + H. Each is normalized as (alpha/pi)(Z alpha)^6/n^3 beta, with the divergent terms in lambda dropped, where
the cutoff is Lambda = lambda (Z alpha)^2 m and "we subtract exactly the term proportional to ln(lambda), but not
ln(2 lambda)" (text after `defbeta1`). Uncertainties as printed: (1) in the last digit; H has none printed.

The map to YPP18's parts for one electron (NOTES.md section 7): YPP18's E_L1 is JCP05's beta_1 term, YPP18's E_L2 (the
current) is JCP05's beta_3, and YPP18's E_L3 (retardation) is JCP05's beta_2; for n = 1 and Z = 1, where YPP18's
theta(k - 1) at 1 hartree and JCP05's ln(lambda) are the same cut, E_Li(YPP18) = beta/pi in units of alpha^7 m.
"""

# (value as printed, uncertainty in the last printed digit or None)
TABLE1 = {
    1: {"beta1": ("-3.26821321", "1"), "beta2": ("-40.64702669", "1"), "beta3": ("16.65533043", "1"),
        "L": ("-27.25990948", "1"), "H": ("-3.66423998", None), "A60": ("-30.92414946", "1")},
    2: {"beta1": ("-6.05740704", "1"), "beta2": ("-39.82965828", "1"), "beta3": ("17.53609997", "1"),
        "L": ("-28.35096535", "1"), "H": ("-3.48949974", None), "A60": ("-31.84046509", "1")},
}


def value(n, key):
    """(value, uncertainty) as mpmath numbers; the uncertainty is the printed digit times the last place."""
    import mpmath as mp
    v, u = TABLE1[n][key]
    places = len(v.split(".")[1])
    return mp.mpf(v), (mp.mpf(u) * mp.mpf(10) ** -places if u is not None else None)


def self_checks():
    """Internal consistency of the typed rows: L = beta1 + beta2 + beta3 and A60 = L + H, exactly in the printed digits."""
    from fractions import Fraction as F
    out = []
    for n, row in TABLE1.items():
        b = [F(row[k][0]) for k in ("beta1", "beta2", "beta3")]
        out.append((n, "L - sum(beta)", sum(b) - F(row["L"][0])))
        out.append((n, "A60 - (L + H)", F(row["L"][0]) + F(row["H"][0]) - F(row["A60"][0])))
    return out


if __name__ == "__main__":
    for n, what, d in self_checks():
        print(f"n = {n}: {what} = {d}")
