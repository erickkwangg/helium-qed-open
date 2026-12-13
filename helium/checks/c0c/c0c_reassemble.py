"""Task C0c (checker, blind): re-assemble every entry of PYP21 Table 5 from the paper's own
formulas and input tables, in interval arithmetic.

    python helium/checks/c0c/c0c_reassemble.py            # prints the report, writes c0c_results.json
    python helium/checks/c0c/c0c_reassemble.py --latex PYP21.tex --latex-r PYP21r.tex
                                                           # also checks the formula provenance lines

Sources (all read in their arXiv LaTeX form):
  PYP21  = Patkos, Yerokhin & Pachucki, Phys. Rev. A 103, 042809 (2021), arXiv:2103.01037v2
           (source file hea7lamb_v2.tex). Formulas: lines 146, 185, 245-258, 272-275, 292,
           297-334, 369-382, 389-403, 412-429, 679-689. Constants: Table 6 caption, lines 864-865.
  PYP21r = Patkos, Yerokhin & Pachucki, Phys. Rev. A 103, 012803 (2021), arXiv:2012.00503v2
           (source file hela7rad_corrected2.tex). He+ vacuum polarization: lines 2215 and 2224;
           delta-function forms of the two- and three-loop terms: lines 2315 and 2324.
Input numbers come only from helium/targets/reference_values.yaml (PYP21 Tables 1-4 and 6,
transcription-checked in task S4). Table 5 is read from the same file, as the target.

This is a checker task: written without opening helium/checks/c0/, C0's task notes, claim
P-005 or tests/test_c0_reassemble.py.

Arithmetic: python-flint arb balls at 256 bits. Every printed input is a ball covering its
rounding interval (+- half a unit of its last printed digit); a stated uncertainty, where
printed, is tracked separately. Results are therefore certified enclosures of what the
printed inputs allow. No new QED is computed: this is bookkeeping on published formulas.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from decimal import Decimal
from pathlib import Path

from flint import arb, ctx

ctx.prec = 256

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
YAML = ROOT / "helium" / "targets" / "reference_values.yaml"
OUT_JSON = HERE / "c0c_results.json"

# SHA-256 of the decompressed arXiv sources read for this task (2026-12-13).
SHA_PYP21 = "df23ca822e693bfae9ecccf49bd80f2bc1f6a1d2e10a4680ffe38ed1b5ddf49e"   # hea7lamb_v2.tex
SHA_PYP21R = "818a6e37a35c5917e5b1de6cb6c4c75a13c01611925d6c368b3132b3509b59d4"  # hela7rad_corrected2.tex


# ----------------------------------------------------------------------------------------
# Reading the transcription-checked inputs
# ----------------------------------------------------------------------------------------
def read_records(path: Path) -> list[dict]:
    """The YAML file is a flat list of records whose fields are JSON-style strings."""
    recs: list[dict] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(r"^  - (\w+): (.*)$", line)
        if m:
            recs.append({})
        else:
            m = re.match(r"^    (\w+): (.*)$", line)
            if not m:
                continue
        key, raw = m.groups()
        recs[-1][key] = json.loads(raw) if raw.startswith('"') else raw
    return recs


def ball(printed_value: str, extra: str | None = None) -> arb:
    """Ball covering the rounding interval of a printed decimal (plus an optional extra radius)."""
    d = Decimal(printed_value)
    exp = d.as_tuple().exponent
    half_ulp = Decimal(5) * Decimal(10) ** (exp - 1)
    rad = half_ulp + (Decimal(extra) if extra else Decimal(0))
    return arb(f"{printed_value} +/- {rad}")


class Inputs:
    def __init__(self, recs: list[dict]):
        pyp = [r for r in recs if r["key"] == "PYP21" and r["arxiv"] == "2103.01037v2"]
        self.Q = {"2^3S": {}, "2^3P": {}}
        self.L = {"2^3S": {}, "2^3P": {}}
        self.sec = {"2^3S": [], "2^3P": []}
        self.t5 = {}
        self.t6 = {}
        for r in pyp:
            loc = r["location"]
            if loc.startswith("Table 4 (oprsQ1)"):
                m = re.match(r"Table 4 \(oprsQ1\), row '\$Q_\{?(\w+?)\}?\s*\$", loc)
                self.Q[r["state"]][m.group(1)] = r
            elif loc.startswith("Table 1 (tab:1)"):
                m = re.search(r"row '\$E_\{(L\d)\}\$'", loc)
                self.L[r["state"]][m.group(1)] = r
            elif loc.startswith("Table 2 (tab:sec:2S1)"):
                self.sec["2^3S"].append(r)
            elif loc.startswith("Table 3 (tab:sec:2P1)"):
                self.sec["2^3P"].append(r)
            elif loc.startswith("Table 5 (tab:ma7)"):
                m = re.match(r"Table 5 \(tab:ma7\), row '(.*)', column '(.*)'$", loc)
                self.t5[(m.group(1), m.group(2))] = r
            elif loc.startswith("Table 6 (tab:5)"):
                m = re.match(r"Table 6 \(tab:5\), row '(.*)' in the (\S+) block, column '(.*)'$", loc)
                self.t6[(m.group(1), m.group(2), m.group(3))] = r

    def q(self, state: str, name: str) -> arb:
        r = self.Q[state][name]
        return ball(r["value"])


def classify_second_order(loc: str) -> str:
    """Name each Table 2/3 row by the operators it contains (read from the printed row label)."""
    if "H_R'" in loc:
        return "A"          # sum' <H_R'|n><n|H_R>/(E0-En), no prefactor
    if "exch" in loc:
        return "exch"       # sum' <H_exch^(5)|n><n|H_R>/(E0-En), no prefactor
    if "_B" in loc:
        return "B"          # spin-orbit-type rows, printed with their prefactor 1/(k pi)
    if "_C" in loc:
        return "C"
    if "_D" in loc:
        return "D"          # spin-spin rows, printed as squares of Q_D matrix elements
    raise ValueError(loc)


# ----------------------------------------------------------------------------------------
# Constants
# ----------------------------------------------------------------------------------------
Z = arb(2)
PI = arb.pi()
LN2 = arb(2).log()
GAMMA_E = arb.const_euler()
ZETA3 = arb(3).zeta()
ZETA5 = arb(5).zeta()
A4 = arb("0.5").polylog(4)           # a_4 = sum 1/(2^n n^4) = Li_4(1/2); PYP21 line 429
INV_ALPHA = ball("137.035999206")    # PYP21 Table 6 caption, line 865 (uncertainty (11) negligible here)
ALPHA = 1 / INV_ALPHA
RYC_HZ = ball("3289841960250.8") * 1000  # PYP21 Table 6 caption, line 864: R_inf c in Hz ((64) negligible)
B50 = ball("-21.55447")              # PYP21 line 414, B_50 = -21.554 47(13); (13) reported separately
B50_U = arb("0.00013")
BETA_PRINTED = ball("27.25990948")   # PYP21 line 686, as printed
LA = (1 / (2 * ALPHA ** 2)).log()    # ln(alpha^-2 / 2), used in PYP21 lines 246, 316, 326, 333, 364
L_ALPHA2 = (1 / ALPHA ** 2).log()    # ln alpha^-2, used in PYP21 line 389
MHZ_PER_A7M = ALPHA ** 5 * 2 * RYC_HZ / arb(10) ** 6   # alpha^7 m c^2/h = alpha^5 * 2 R_inf c


def F(p: int, q: int = 1) -> arb:
    return arb(p) / arb(q)


# ----------------------------------------------------------------------------------------
# The formulas, transcribed with their source lines
# ----------------------------------------------------------------------------------------
def e_exch_first(Q) -> arb:
    """PYP21 lines 245-257: <H_exch^(7)> (the part of E_exch before '+ E_exch^sec' on line 258)."""
    t = (LA * (-F(22, 45) * Z * Q["3"] - F(19, 90) * Q["6T"] - F(4, 15) * Q["10"]
               + F(2, 15) * Z * Q["18"] - F(1, 15) * Z * Q["62"])                      # 246-248
         + (-F(772, 675) + F(22, 45) * LN2) * Z * Q["3"]                                   # 249
         + (F(7937, 2700) - F(9, 10) * LN2) * Q["6T"]                                       # 251
         + (-F(617, 1800) - F(8, 15) * LN2) * Q["10"] + (F(841, 1800) + F(2, 3) * LN2) * Z * Q["18"]  # 252
         + F(31, 240) * Q["25"] + F(44, 45) * Z * Q["52"]                                    # 253
         + F(8, 15) * Q["54"] - F(33, 10) * Q["55"]                                          # 255
         - F(4, 15) * Z * Q["58"] - F(7, 10) * Q["60"] + F(7, 24) * Q["61"]                 # 256
         + (F(14, 225) + F(1, 15) * LN2) * Z * Q["62"] + F(2, 15) * Z * Q["63"])            # 257
    return t / PI


def e_exch_sec(Q, T_exch) -> arb:
    """PYP21 lines 272-275: 2<H_exch^(5) G H_R> + 7/(6 pi) [Q9 (Z Q53 - Q7) + Q10 - Z Q59].
    T_exch is the Table 2/3 row sum' <H_exch^(5)|n><n|H_R>/(E0-En) (lines 497-501, 544-548)."""
    return 2 * T_exch + F(7, 6) / PI * (Q["9"] * (Z * Q["53"] - Q["7"]) + Q["10"] - Z * Q["59"])


def e_se_first(Q, E0, E4) -> arb:
    """PYP21 lines 297-326: the one-loop self-energy without E_SE^sec."""
    Z2, Z3 = Z ** 2, Z ** 3
    t = (-F(20, 9) * E0 * E4                                                                 # 298
         + (F(491, 1800) * E0 + F(3641, 3600) * Z2 - F(1289, 360) * Z2 * LN2 - F(5, 36) * PI ** 2 * Z2
            + F(8, 3) * Z2 * LN2 ** 2 + F(5, 18) * Q["7"] + F(5, 4) * Z2 * ZETA3) * Z * Q["1"]   # 298-299
         - (491 + 509 * Z) / 1800 * Z * Q["3"]                                               # 301
         + F(509, 3600) * Z * Q["4"] - F(1039, 1350) * Q["6T"]                               # 302
         + F(10, 9) * E4 * Q["7"]                                                            # 303
         + (F(403, 90) - F(2, 3) * LN2) * Q["10"]                                            # 304
         + F(10, 9) * E0 * Z2 * Q["11"]                                                      # 305
         + F(20, 9) * E0 * Z2 * Q["12"] - F(20, 9) * E0 * Z * Q["13"]                        # 306
         - F(20, 9) * Z2 * Q["14"]                                                           # 307
         + F(20, 9) * Z3 * Q["15"] - F(10, 9) * Z2 * Q["16"] + F(10, 9) * Z * Q["17"]        # 308
         - F(1271, 360) * Z * Q["18"]                                                        # 309
         + F(5, 9) * Z2 * Q["21"] + F(5, 9) * Z2 * Q["22"]                                   # 311
         + F(10, 9) * Z * Q["24"] + F(1, 60) * Q["25"] - F(5, 9) * Z * Q["28"]              # 312
         + F(779, 3600) * Z * Q["51"] + F(10, 9) * E0 ** 2 * Z * Q["53"] - F(4, 3) * Q["54"]  # 313
         + F(163, 120) * Z2 * Q["57"]                                                        # 315
         + LA * (-F(8, 3) * E0 * E4                                                          # 316
                 + (-E0 / 15 + F(53, 120) * Z2 + F(5, 3) * Z2 * LN2 + F(1, 3) * Q["7"]) * Z * Q["1"]  # 316-317
                 + (1 - 11 * Z) / 15 * Z * Q["3"]                                            # 317
                 + F(11, 30) * Z * Q["4"] - F(49, 45) * Q["6T"]                              # 318
                 + F(4, 3) * E4 * Q["7"] + 2 * Q["10"]                                       # 319
                 + F(4, 3) * E0 * Z2 * Q["11"] + F(8, 3) * E0 * Z2 * Q["12"]
                 - F(8, 3) * E0 * Z * Q["13"] - F(8, 3) * Z2 * Q["14"]                       # 320
                 + F(8, 3) * Z3 * Q["15"] - F(4, 3) * Z2 * Q["16"] + F(4, 3) * Z * Q["17"]   # 322
                 - F(8, 3) * Z * Q["18"] + F(2, 3) * Z2 * Q["21"] + F(2, 3) * Z2 * Q["22"]
                 + F(4, 3) * Z * Q["24"] - F(2, 3) * Z * Q["28"]                             # 323
                 + F(11, 30) * Z * Q["51"] + F(4, 3) * E0 ** 2 * Z * Q["53"] + Z2 * Q["57"])  # 325
         - F(1, 2) * LA ** 2 * Z3 * Q["1"])                                                  # 326
    return t / PI


def e_se_sec_spin_independent(T_A) -> arb:
    """PYP21 lines 333-334 (= the Q'_A term of lines 369 and 377, with Q'_A from line 364)."""
    return (F(5, 9) + F(2, 3) * LA) * T_A / PI


def e_vp_first(Q, E0, E4) -> arb:
    """PYP21 lines 389-396: the one-loop vacuum polarization without E_VP^sec."""
    Z2, Z3 = Z ** 2, Z ** 3
    t = (F(8, 15) * E0 * E4
         + (-E0 / 105 + F(137, 1050) * Z2 - PI ** 2 / 54 * Z2 - F(1, 15) * Q["7"]
            - F(1, 15) * Z2 * L_ALPHA2) * Z * Q["1"]                                         # 389
         + (1 + 13 * Z) / 105 * Z * Q["3"] - F(13, 210) * Z * Q["4"]                          # 390
         + F(13, 63) * Q["6T"] - F(4, 15) * E4 * Q["7"] - F(4, 15) * E0 * Z2 * Q["11"]
         - F(8, 15) * E0 * Z2 * Q["12"]                                                      # 391
         + F(8, 15) * E0 * Z * Q["13"] + F(8, 15) * Z2 * Q["14"] - F(8, 15) * Z3 * Q["15"]
         + F(4, 15) * Z2 * Q["16"]                                                           # 392
         - F(4, 15) * Z * Q["17"] - F(2, 15) * Z2 * Q["21"]                                  # 393
         - F(2, 15) * Z2 * Q["22"] - F(4, 15) * Z * Q["24"] + F(2, 15) * Z * Q["28"]        # 394
         - F(13, 210) * Z * Q["51"] - F(4, 15) * E0 ** 2 * Z * Q["53"] + Z2 / 15 * Q["57"])  # 395
    return t / PI


def e_vp_sec(T_A) -> arb:
    """PYP21 lines 402-403: -2/(15 pi) <H_R' G H_R>."""
    return -F(2, 15) * T_A / PI


C_3LOOP = (-F(568, 9) * A4 + F(85, 24) * ZETA5 - F(121, 72) * PI ** 2 * ZETA3
           - F(84071, 2304) * ZETA3 - F(71, 27) * LN2 ** 4 - F(239, 135) * PI ** 2 * LN2 ** 2
           + F(4787, 108) * PI ** 2 * LN2 + F(1591, 3240) * PI ** 4 - F(252251, 9720) * PI ** 2
           + F(679441, 93312))                                                               # PYP21 lines 419-426


def e_rad2(Q1) -> arb:
    """PYP21 line 412: Z^2/(2 pi^2) Q1 B50."""
    return Z ** 2 / (2 * PI ** 2) * Q1 * B50


def e_rad3(Q1) -> arb:
    """PYP21 lines 418-427: Z/(2 pi^3) Q1 [...]."""
    return Z / (2 * PI ** 3) * Q1 * C_3LOOP


# He+ (1S), Z = 2 -----------------------------------------------------------------------
LAMBDA = ALPHA ** 2                  # PYP21 line 689: Lambda -> alpha^2
DELTA_1S = Z ** 3 / PI               # <delta^3(r)> for the hydrogenic 1s state, |psi(0)|^2 = Z^3/pi


def he_se() -> arb:
    """PYP21 lines 679-682 (the same F_H as PYP21r lines 1901-1905, from Pachucki 1993 Eq. (5.116))."""
    lnL = LAMBDA.log()
    t = (-F(121, 60) + F(5, 2) * ZETA3 - F(5, 18) * PI ** 2 - F(61, 90) * LN2 - 3 * LN2 ** 2
         + (Z * ALPHA).log() * (F(163, 30) - 4 * (2 * LAMBDA).log())
         - F(5, 3) * lnL - F(22, 3) * LN2 * lnL + lnL ** 2)
    return Z ** 6 / PI * t


def he_l(beta: arb) -> arb:
    """PYP21 lines 683-685, with beta from line 686 (its sign is decided in the report)."""
    x = (LAMBDA / (Z * ALPHA) ** 2).log()
    return Z ** 6 / PI * (beta + (F(5, 3) + F(22, 3) * LN2) * x - x ** 2)


def he_vp(with_inv_pi: bool) -> arb:
    """PYP21r line 2215 at n = 1 (Uehling), plus the Wichmann-Kroll term of line 2224 with
    <Z^3 delta^3(r)> = Z^6/pi. Line 2215 as printed has no 1/pi; 'with_inv_pi' adds it."""
    n = arb(1)
    psi_n = -GAMMA_E                 # digamma(1) = -gamma
    ue = Z ** 6 * (F(19, 35) / n ** 5 - F(4, 15) / n ** 4 - F(1724, 1575) / n ** 3
                   + F(4, 15) / n ** 3 * (GAMMA_E + psi_n - (n / 2).log())
                   - F(2, 15) / n ** 3 * (1 / (Z * ALPHA) ** 2).log())
    if with_inv_pi:
        ue = ue / PI
    wk = (F(19, 45) - PI ** 2 / 27) * Z ** 3 * DELTA_1S
    return ue + wk


def he_rad2() -> arb:
    """PYP21r line 2315 for one electron: (Z^2/pi) <delta^3(r)> B50 = Z^5 B50/pi^2."""
    return Z ** 2 / PI * DELTA_1S * B50


def he_rad3() -> arb:
    """PYP21r line 2324 for one electron: (Z/pi^2) <delta^3(r)> [...] = Z^4 [...]/pi^3."""
    return Z / PI ** 2 * DELTA_1S * C_3LOOP


# ----------------------------------------------------------------------------------------
# Helpers for reporting
# ----------------------------------------------------------------------------------------
def fmt(x: arb, digits: int = 6) -> str:
    """Midpoint with 'digits' decimals and the ball radius."""
    if x.rad() == 0 and x.mid() == 0:
        return "0"
    return f"{float(x.mid()):.{digits}f} +- {float(x.rad()):.1e}"


def mid(x: arb) -> float:
    return float(x.mid())


def verdict(x: arb, printed: str) -> tuple[str, float]:
    """Compare a computed ball with a printed value t (n decimals).
    'match': the ball meets [t - half unit, t + half unit] (consistent with correct rounding).
    Otherwise the distance from the ball to t, in units of the last printed digit."""
    d = Decimal(printed)
    unit = Decimal(10) ** d.as_tuple().exponent
    lo, hi = Decimal(str(float(x.lower()))), Decimal(str(float(x.upper())))
    a, b = d - unit / 2, d + unit / 2
    if hi >= a and lo <= b:
        return "match", 0.0
    dist = (lo - d) if lo > d else (d - hi)
    return ("last-digit" if dist < unit else "DIFFERS"), float(dist / unit)


def strip_unc(printed: str) -> tuple[str, str | None]:
    m = re.match(r"^\s*(-?[\d.]+)(?:\((\d+(?:\.\d+)?)\))?\s*$", printed)
    return m.group(1), m.group(2)


# ----------------------------------------------------------------------------------------
# Spin traces behind the prefactors 2/3, 1/3, 1/3 of PYP21 lines 369-374
# ----------------------------------------------------------------------------------------
def spin_trace_check(seed: int = 1) -> list[str]:
    """With explicit Pauli matrices for two electrons, average over the three triplet states:
    (a) <S+^i S+^j> = (2/3) delta_ij, S+ = (s1 + s2)/2 in sigma units (line 343);
    (b) <S-^i P_singlet S-^j> = (1/3) delta_ij, S- = (s1 - s2)/2 (line 349);
    (c) <(A_ij s1^i s2^j / 2)(B_kl s1^k s2^l / 2)> = (1/3) A_ij B_ij for symmetric traceless A, B (line 353).
    Exact rational arithmetic is not needed here: the entries are small integers over 2, 4, 12."""
    import numpy as np
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    one = np.eye(2)
    s1 = [np.kron(m, one) for m in (sx, sy, sz)]
    s2 = [np.kron(one, m) for m in (sx, sy, sz)]
    up, dn = np.array([1, 0]), np.array([0, 1])
    trip = [np.kron(up, up), (np.kron(up, dn) + np.kron(dn, up)) / np.sqrt(2), np.kron(dn, dn)]
    sing = (np.kron(up, dn) - np.kron(dn, up)) / np.sqrt(2)
    Psing = np.outer(sing, sing.conj())
    Sp = [(a + b) / 2 for a, b in zip(s1, s2)]
    Sm = [(a - b) / 2 for a, b in zip(s1, s2)]
    avg = lambda op: sum(v.conj() @ op @ v for v in trip) / 3
    a = np.array([[avg(Sp[i] @ Sp[j]) for j in range(3)] for i in range(3)])
    b = np.array([[avg(Sm[i] @ Psing @ Sm[j]) for j in range(3)] for i in range(3)])
    rng = np.random.default_rng(seed)
    def sym_traceless():
        m = rng.normal(size=(3, 3)); m = m + m.T
        return m - np.trace(m) / 3 * np.eye(3)
    A, B = sym_traceless(), sym_traceless()
    HA = sum(A[i, j] * s1[i] @ s2[j] for i in range(3) for j in range(3)) / 2
    HB = sum(B[i, j] * s1[i] @ s2[j] for i in range(3) for j in range(3)) / 2
    c = avg(HA @ HB) / np.sum(A * B)
    ok_a = np.allclose(a, 2 / 3 * np.eye(3))
    ok_b = np.allclose(b, 1 / 3 * np.eye(3))
    ok_c = abs(c - 1 / 3) < 1e-12
    return [f"spin traces: (a) <S+ S+> = {a[0, 0].real:.12f} delta (2/3 expected) {'OK' if ok_a else 'FAIL'}; "
            f"(b) <S- P_singlet S-> = {b[0, 0].real:.12f} delta (1/3 expected) {'OK' if ok_b else 'FAIL'}; "
            f"(c) tensor factor = {c.real:.12f} (1/3 expected) {'OK' if ok_c else 'FAIL'}"]


# ----------------------------------------------------------------------------------------
# Main computation
# ----------------------------------------------------------------------------------------
STATES = ("2^3S", "2^3P")
ROWS = [("$E_L^{(7)}$", "E_L"), ("$E^{(7)}_{\\rm SE}$", "E_SE"), ("$E^{(7)}_{\\rm VP}$", "E_VP"),
        ("$E^{(7)}_{\\rm rad2}$", "E_rad2"), ("$E^{(7)}_{\\rm rad3}$", "E_rad3"),
        ("$E^{(7)}_{\\rm exch}$", "E_exch"), ("$E^{(7)}$", "E7"), ("$E^{(7)}$\\,[MHz]", "E7_MHz"),
        ("${\\rm He} - {\\rm He}^+$\\,[MHz]", "HeMinusHeplus_MHz")]


def compute(inp: Inputs) -> dict:
    res: dict = {"inputs": {}, "states": {}, "readings": {}}
    lines: list[str] = []
    P = lines.append

    P("C0c blind re-assembly of PYP21 Table 5 (arXiv:2103.01037v2), interval arithmetic (arb, 256 bits)")
    P("Inputs: helium/targets/reference_values.yaml (PYP21 Tables 1-4, 6; transcription-checked in S4)")
    P("")
    P(f"constants: 1/alpha = 137.035999206 (Table 6 caption), R_inf c = 3.2898419602508e15 Hz")
    P(f"  ln(alpha^-2/2) = {fmt(LA, 12)}")
    P(f"  1 alpha^7 m = {fmt(MHZ_PER_A7M, 10)} MHz  (alpha^5 * 2 R_inf c)")
    P(f"  three-loop bracket of lines 419-426 = {fmt(C_3LOOP, 12)}")
    P(f"  a_4 = Li_4(1/2) = {fmt(A4, 12)}  (line 429 prints 0.517 479 061...)")
    for line in spin_trace_check():
        P(line)
    P("")

    # E0 and E^(4) from Table 6, (m/M)^0 column: He minus He+(1S) at orders alpha^2 and alpha^4.
    E0, E4 = {}, {}
    for st in STATES:
        a2 = inp.t6[("$\\alpha^2$", st, "(m/M)^0")]
        a4 = inp.t6[("$\\alpha^4$", st, "(m/M)^0")]
        a2v, a2u = strip_unc(a2["printed"])
        a4v, a4u = strip_unc(a4["printed"])
        hz2 = 2 * RYC_HZ / arb(10) ** 6                          # MHz per hartree (alpha^2 m)
        E0[st] = ball(a2v, a2u) / hz2 - Z ** 2 / 2               # He+(1S): -Z^2/2
        E4[st] = ball(a4v, a4u) / (hz2 * ALPHA ** 2) - Z ** 4 / 8  # He+(1S) Dirac alpha^4 term: -Z^4/8
        P(f"{st}: E0 = {fmt(E0[st], 14)} (from Table 6 alpha^2 (m/M)^0 = {a2['printed']} MHz)")
        P(f"{st}: E4 = <H^(4)> = {fmt(E4[st], 10)} (from Table 6 alpha^4 (m/M)^0 = {a4['printed']} MHz)")
        res["inputs"][st] = {"E0": mid(E0[st]), "E4": mid(E4[st])}
    ref_e0_2S = arb("-2.17522937823679130573897827820681125")
    P(f"  check: E0(2^3S) - Aznabaev, Bekbaev & Korobov, PRA 98, 012510 (2018), Table II = "
      f"{fmt(E0['2^3S'] - ref_e0_2S, 3)} (contains 0: {(E0['2^3S'] - ref_e0_2S).contains(0)})")
    P("")

    computed: dict = {st: {} for st in STATES + ("He+(1S)",)}
    detail: dict = {st: {} for st in STATES}
    for st in STATES:
        Q = {k: inp.q(st, k) for k in inp.Q[st]}
        # Table 1: E_L = E_L1 + E_L2 + E_L3 (line 185)
        EL = arb(0)
        u2, ulin = Decimal(0), Decimal(0)
        for k in ("L1", "L2", "L3"):
            v, u = strip_unc(inp.L[st][k]["printed"])
            EL += ball(v)
            u2 += Decimal(u) ** 2 * (Decimal(10) ** Decimal(v).as_tuple().exponent) ** 2
            ulin += Decimal(u) * Decimal(10) ** Decimal(v).as_tuple().exponent
        uq = float(u2.sqrt())
        # Tables 2 and 3: second-order rows
        rows = {"A": [], "exch": [], "B": [], "C": [], "D": []}
        for r in inp.sec[st]:
            v, u = strip_unc(r["printed"])
            rows[classify_second_order(r["location"])].append(ball(v, str(Decimal(u) * Decimal(10) ** Decimal(v).as_tuple().exponent) if u else None))
        assert len(rows["A"]) == 1 and len(rows["exch"]) == 1
        T_A, T_exch = rows["A"][0], rows["exch"][0]
        SB, SC, SD = sum(rows["B"], arb(0)), sum(rows["C"], arb(0)), sum(rows["D"], arb(0))
        X = SB + SC + SD

        exch1, exch2 = e_exch_first(Q), e_exch_sec(Q, T_exch)
        se1, se_si = e_se_first(Q, E0[st], E4[st]), e_se_sec_spin_independent(T_A)
        vp1, vp2 = e_vp_first(Q, E0[st], E4[st]), e_vp_sec(T_A)
        r2, r3 = e_rad2(Q["1"]), e_rad3(Q["1"])

        readings = {
            "rows once (as printed)": se1 + se_si + X,
            "only Q_D rows twice (Q'_D = 2 Q_D)": se1 + se_si + SB + SC + 2 * SD,
            "B and C rows twice, Q_D rows once": se1 + se_si + 2 * (SB + SC) + SD,
            "all spin-dependent rows twice": se1 + se_si + 2 * X,
        }
        t5_se = inp.t5[("$E^{(7)}_{\\rm SE}$", st)]["printed"]
        need = (ball(t5_se) - se1 - se_si) / X
        detail[st] = {"EL": EL, "EL_u_quad": uq, "EL_u_lin": float(ulin), "exch1": exch1, "exch2": exch2,
                      "se1": se1, "se_si": se_si, "SB": SB, "SC": SC, "SD": SD, "X": X, "vp1": vp1,
                      "vp2": vp2, "r2": r2, "r3": r3, "readings": readings, "need": need}
        computed[st]["E_L"] = EL
        computed[st]["E_exch"] = exch1 + exch2
        computed[st]["E_VP"] = vp1 + vp2
        computed[st]["E_rad2"] = r2
        computed[st]["E_rad3"] = r3
        computed[st]["E_SE readings"] = readings

    # He+ column
    he = computed["He+(1S)"]
    he["E_L (beta as printed, +)"] = he_l(BETA_PRINTED)
    he["E_L (beta negative)"] = he_l(-BETA_PRINTED)
    he["E_SE"] = he_se()
    he["E_VP (line 2215 as printed)"] = he_vp(False)
    he["E_VP (line 2215 with 1/pi)"] = he_vp(True)
    he["E_rad2"] = he_rad2()
    he["E_rad3"] = he_rad3()
    he["E_exch"] = arb(0)

    # ---------------- report ----------------
    for st in STATES:
        d = detail[st]
        P(f"=== {st} ===")
        P(f"E_L   = E_L1 + E_L2 + E_L3 = {fmt(d['EL'])}   published u: quadrature {d['EL_u_quad']:.4f}, linear {d['EL_u_lin']:.4f}")
        P(f"E_exch: <H_exch^(7)> = {fmt(d['exch1'])}; E_exch^sec = {fmt(d['exch2'])}; total {fmt(d['exch1'] + d['exch2'])}")
        P(f"E_SE: first-order part (lines 297-326) = {fmt(d['se1'])}")
        P(f"      spin-independent second order (1/pi)(5/9 + 2/3 ln) T_A = {fmt(d['se_si'])}")
        P(f"      spin-dependent rows as printed: B = {fmt(d['SB'])}, C = {fmt(d['SC'])}, D = {fmt(d['SD'])}; sum X = {fmt(d['X'])}")
        for name, val in d["readings"].items():
            P(f"      E_SE with {name:38s} = {fmt(val)}")
        P(f"      multiplier m on X that Table 5's E_SE ({inp.t5[('$E^{(7)}_{\\rm SE}$', st)]['printed']}) needs: m = {fmt(d['need'], 4)}")
        P(f"E_VP: first-order part = {fmt(d['vp1'])}; second order = {fmt(d['vp2'])}; total {fmt(d['vp1'] + d['vp2'])}")
        P(f"E_rad2 = {fmt(d['r2'])}   (B50 uncertainty 0.00013 changes it by {float(abs(Z**2/(2*PI**2)*inp.q(st,'1')*B50_U).mid()):.1e})")
        P(f"E_rad3 = {fmt(d['r3'])}")
        P("")
    P("=== He+(1S), Z = 2 ===")
    for k, v in he.items():
        P(f"{k:32s} = {fmt(v)}")
    a60_neg = (he["E_L (beta negative)"] + he["E_SE"]) * PI / Z ** 6
    a60_pos = (he["E_L (beta as printed, +)"] + he["E_SE"]) * PI / Z ** 6
    Lz = (1 / (Z * ALPHA) ** 2).log()
    A61 = F(28, 3) * LN2 - F(21, 20)
    P(f"(E_L + E_SE) pi/Z^6 = A60 + A61 L - L^2 with L = ln(Z alpha)^-2, A61 = 28/3 ln2 - 21/20; implied A60:")
    P(f"   beta negative: A60 = {fmt(a60_neg - A61 * Lz + Lz ** 2, 8)};  beta as printed: A60 = {fmt(a60_pos - A61 * Lz + Lz ** 2, 8)}")
    P("")

    # ---------------- totals under the readings ----------------
    choices = {
        "S0: every formula as printed, rows once": dict(beta=+1, vp_pi=False, se="rows once (as printed)"),
        "S1: beta negative, 1/pi restored, rows once": dict(beta=-1, vp_pi=True, se="rows once (as printed)"),
        "S2: beta negative, 1/pi restored, only Q_D rows twice": dict(beta=-1, vp_pi=True, se="only Q_D rows twice (Q'_D = 2 Q_D)"),
        "S3: beta negative, 1/pi restored, all spin-dependent rows twice": dict(beta=-1, vp_pi=True, se="all spin-dependent rows twice"),
    }
    table5 = {}
    for row, key in ROWS:
        for st in STATES + ("He+(1S)",):
            r = inp.t5.get((row, st))
            if r:
                table5[(key, st)] = r["printed"]
    out_scen = {}
    for sname, ch in choices.items():
        P(f"=== Scenario {sname} ===")
        vals = {}
        he_vals = {
            "E_L": he["E_L (beta negative)"] if ch["beta"] < 0 else he["E_L (beta as printed, +)"],
            "E_SE": he["E_SE"],
            "E_VP": he["E_VP (line 2215 with 1/pi)"] if ch["vp_pi"] else he["E_VP (line 2215 as printed)"],
            "E_rad2": he["E_rad2"], "E_rad3": he["E_rad3"], "E_exch": he["E_exch"],
        }
        vals["He+(1S)"] = he_vals
        for st in STATES:
            c = computed[st]
            vals[st] = {"E_L": c["E_L"], "E_SE": c["E_SE readings"][ch["se"]], "E_VP": c["E_VP"],
                        "E_rad2": c["E_rad2"], "E_rad3": c["E_rad3"], "E_exch": c["E_exch"]}
        for st in STATES + ("He+(1S)",):
            v = vals[st]
            v["E7"] = v["E_L"] + v["E_SE"] + v["E_VP"] + v["E_rad2"] + v["E_rad3"] + v["E_exch"]
            v["E7_MHz"] = v["E7"] * MHZ_PER_A7M
        for st in STATES:
            vals[st]["HeMinusHeplus_MHz"] = (vals[st]["E7"] - vals["He+(1S)"]["E7"]) * MHZ_PER_A7M
        n_match = n_last = n_diff = 0
        entries = []
        for row, key in ROWS:
            for st in STATES + ("He+(1S)",):
                if (key, st) not in table5:
                    continue
                printed = table5[(key, st)]
                pv, pu = strip_unc(printed)
                x = vals[st][key]
                v_, dist = verdict(x, pv)
                n_match += v_ == "match"
                n_last += v_ == "last-digit"
                n_diff += v_ == "DIFFERS"
                entries.append({"row": key, "state": st, "table5": printed, "computed_mid": mid(x),
                                "computed_rad": float(x.rad()), "verdict": v_, "distance_units": dist})
                P(f"  {key:18s} {st:8s} Table 5 {printed:>16s}   computed {fmt(x, 7):>34s}   {v_}"
                  + (f" ({dist:.2f} units)" if v_ != "match" else ""))
        P(f"  -> {n_match} match, {n_last} last-digit, {n_diff} differ (of {len(entries)})")
        P("")
        out_scen[sname] = {"choices": ch, "entries": entries,
                           "counts": {"match": n_match, "last-digit": n_last, "differs": n_diff}}
    res["scenarios"] = out_scen
    res["detail"] = {st: {k: (mid(v) if isinstance(v, arb) else v) for k, v in d.items()
                          if k not in ("readings",)} | {"readings": {k: mid(v) for k, v in d["readings"].items()},
                                                         "need_rad": float(d["need"].rad())}
                     for st, d in detail.items()}
    res["he_plus"] = {k: mid(v) for k, v in he.items()}
    res["A60_implied"] = {"beta_negative": mid(a60_neg - A61 * Lz + Lz ** 2),
                          "beta_as_printed": mid(a60_pos - A61 * Lz + Lz ** 2)}
    res["report_lines"] = lines
    return res


# ----------------------------------------------------------------------------------------
# Optional provenance check against the LaTeX sources
# ----------------------------------------------------------------------------------------
PROVENANCE_PYP21 = [  # (line, tokens that must appear on that line of hea7lamb_v2.tex)
    (146, [r"E_L^{(7)} + E^{(7)}_{\rm exch} + E^{(7)}_{\rm rad}"]),
    (185, ["E_{L1} + E_{L2} + E_{L3}"]),
    (246, [r"\frac{22}{45}Z\,Q_3", r"\frac{19}{90} Q_{6T}", r"\frac{4}{15}Q_{10}"]),
    (247, [r"\frac{2}{15}Z\,Q_{18}"]), (248, [r"\frac{1}{15}Z\,Q_{62}"]),
    (249, [r"-\frac{772}{675} + \frac{22}{45}\ln2"]),
    (251, [r"\frac{7937}{2700}-\frac{9}{10}\ln2"]),
    (252, [r"-\frac{617}{1800}-\frac{8}{15}\ln2", r"\frac{841}{1800}+\frac23\ln2"]),
    (253, [r"\frac{31}{240} Q_{25}", r"\frac{44}{45}Z\,Q_{52}"]),
    (255, [r"\frac{8}{15} Q_{54} - \frac{33}{10} Q_{55}"]),
    (256, [r"\frac{4}{15} Z\, Q_{58}", r"\frac{7}{10} Q_{60} + \frac{7}{24} Q_{61}"]),
    (257, [r"\frac{14}{225}+\frac{1}{15}\ln2", r"\frac{2}{15} Z\, Q_{63}"]),
    (272, [r"2\,\bigg\langle H_\textrm{exch}^{(5)}\frac{1}{(E_0-H_0)'}H_R\bigg\rangle"]),
    (274, [r"\frac{7}{6\pi}\Big[Q_9 ( Z\,Q_{53}- Q_7)"]), (275, [r"Q_{10} - Z\,Q_{59}"]),
    (292, [r"E^{(7)}_{\rm SE} + E^{(7)}_{\rm VP} + E^{(7)}_{\rm rad2} + E^{(7)}_{\rm rad3}"]),
    (298, [r"-\frac{20}{9} E_0 E^{(4)}", r"\frac{491}{1800}E_0 + \frac{3641}{3600} Z^2-\frac{1289}{360}Z^2\ln2 -\frac{5}{36} \pi^2Z^2"]),
    (299, [r"\frac{8}{3}Z^2\ln^2 2+ \frac{5}{18} Q_7  + \frac54Z^2\,\zeta(3)"]),
    (301, [r"\frac{491+509Z}{1800}Z\, Q_3"]),
    (302, [r"\frac{509}{3600}Z\,Q_4  - \frac{1039}{1350} Q_{6T}"]),
    (303, [r"\frac{10}{9} E^{(4)} Q_7"]), (304, [r"\frac{403}{90}-\frac23\ln2"]),
    (305, [r"\frac{10}{9} E_0 Z^2\,Q_{11}"]),
    (306, [r"\frac{20}{9} E_0 Z^2 \,Q_{12} - \frac{20}{9} E_0 Z \,Q_{13}"]),
    (307, [r"-\frac{20}{9} Z^2 \,Q_{14}"]),
    (308, [r"\frac{20}{9} Z^3 \,Q_{15}- \frac{10}{9} Z^2 \,Q_{16} + \frac{10}{9} Z \, Q_{17}"]),
    (309, [r"- \frac{1271}{360} Z\, Q_{18}"]),
    (311, [r"\frac{5}{9} Z^2\, Q_{21}  + \frac59 Z^2\, Q_{22}"]),
    (312, [r"\frac{10}{9} Z\,Q_{24}+ \frac{1}{60} Q_{25} - \frac{5}{9}Z\,Q_{28}"]),
    (313, [r"\frac{779}{3600} Z\, Q_{51}+\frac{10}{9} E_0^2 Z \,Q_{53}-\frac43 Q_{54}"]),
    (315, [r"\frac{163}{120} Z^2\, Q_{57}"]),
    (316, [r"-\frac83 E_0 E^{(4)}+\bigg(-\frac{E_0}{15} + \frac{53}{120}Z^2 + \frac53 Z^2\ln2"]),
    (317, [r"\frac13 Q_7\bigg)Z\,Q_1 +\frac{1-11Z}{15}Z\,Q_3"]),
    (318, [r"\frac{11}{30}Z\,Q_4  - \frac{49}{45} Q_{6T}"]),
    (319, [r"\frac43 E^{(4)} Q_7  + 2\, Q_{10}"]),
    (320, [r"\frac43 E_0 Z^2\,Q_{11} + \frac83 E_0 Z^2\, Q_{12} - \frac83 E_0 Z\,Q_{13}-\frac83 Z^2 \, Q_{14}"]),
    (322, [r"\frac83 Z^3 \, Q_{15} - \frac43 Z^2 \,Q_{16} + \frac43 Z\,Q_{17}"]),
    (323, [r"- \frac83 Z\,Q_{18} + \frac23 Z^2\,Q_{21} + \frac23 Z^2 \,Q_{22} + \frac43 Z\,Q_{24}- \frac23 Z\,Q_{28}"]),
    (325, [r"\frac{11}{30} Z\,Q_{51}+ \frac43 E_0^2 Z\,Q_{53}+Z^2 \,Q_{57}"]),
    (326, [r"-\frac12\ln^2\frac{\alpha^{-2}}{2} Z^3\,Q_1"]),
    (333, [r"\frac1\pi\bigg(\frac59+\frac23\ln\frac{\alpha^{-2}}{2}\bigg)"]),
    (370, [r"\frac{2}{3}\,\langle 2^3S|Q'^j_B"]), (372, [r"\frac{1}{3}\,\langle 2^3S|Q'^j_C"]),
    (373, [r"\frac{1}{3}\,\langle 2^3S|Q'^{ij}_D"]),
    (389, [r"\frac{8}{15} E_0 E^{(4)}", r"-\frac{E_0}{105} + \frac{137}{1050}Z^2 - \frac{\pi^2}{54} Z^2 - \frac{1}{15} Q_7-\frac{1}{15}Z^2\,\ln\alpha^{-2}"]),
    (390, [r"\frac{1+13Z}{105}Z\, Q_3 - \frac{13}{210} Z\,Q_4"]),
    (391, [r"\frac{13}{63} Q_{6T} - \frac{4}{15} E^{(4)} Q_7  - \frac{4}{15} E_0 Z^2\, Q_{11} - \frac{8}{15} E_0 Z^2\, Q_{12}"]),
    (392, [r"\frac{8}{15} E_0 Z\, Q_{13} + \frac{8}{15} Z^2 \, Q_{14} - \frac{8}{15} Z^3 \, Q_{15}+ \frac{4}{15}Z^2 \, Q_{16}"]),
    (393, [r"- \frac{4}{15}Z\,Q_{17}  - \frac{2}{15} Z^2\, Q_{21}"]),
    (394, [r"-\frac{2}{15} Z^2\, Q_{22} - \frac{4}{15} Z\, Q_{24} + \frac{2}{15} Z\, Q_{28}"]),
    (395, [r"- \frac{13}{210} Z\, Q_{51} - \frac{4}{15} E_0^2 Z\, Q_{53}+ \frac{Z^2}{15} Q_{57}"]),
    (402, [r"-\frac{2}{15\pi}"]),
    (412, [r"\frac{Z^2}{2\pi^2}\,Q_1\, B_{50}"]), (414, [r"B_{50} = -21.554\,47\,(13)"]),
    (418, [r"\frac{Z}{2\pi^3}\,Q_1"]),
    (419, [r"-{{568\,{a_4}}\over{9}}+{{85\,\zeta(5)}\over{24}}"]),
    (420, [r"-{{121\,\pi^{2}\,\zeta(3)}\over{72}}"]),
    (421, [r"-{{84\,071\,\zeta(3)}\over{2304}} -{{71\,\ln ^{4}2}\over{27}}"]),
    (422, [r"-{{239\,\pi^{2}\,\ln^{2}2}\over{135}}"]),
    (424, [r"+{{4787\,\pi^{2}\,\ln 2}\over{108}}"]), (425, [r"+{{1591\,\pi^{4}}\over{3240}}"]),
    (426, [r"-{{252\,251\,\pi^{2}}\over{9720}}+{679\,441\over93\,312}"]),
    (680, [r"-\frac{121}{60}+\frac{5}{2}\, \zeta(3)-\frac{5}{18}\, \pi^2-\frac{61}{90}\, \ln2"]),
    (681, [r"-3\, \ln^2 2 +\ln(Z\,\alpha)\, \bigg[\frac{163}{30}-4\,\ln(2\,\Lambda)\bigg]"]),
    (682, [r"-\frac{5}{3}\,\ln\Lambda-\frac{22}{3}\, \ln 2\, \ln\Lambda+\ln^2\Lambda"]),
    (684, [r"\beta + \biggl(\frac{5}{3} + \frac{22}{3}\,\ln2\biggr) \ln\biggl[\frac{\Lambda}{(Z\,\alpha)^2}\biggr]",
           r"- \ln^2\biggl[\frac{\Lambda}{(Z\,\alpha)^2}\biggr]"]),
    (686, [r"\beta = \beta_1+\beta_2+\beta_3 = 27.25990948", "Z=2"]),
    (689, [r"\Lambda\rightarrow\alpha^2"]),
    (864, [r"3.289\,841\,960\,250\,8(64) \times 10^{15}"]), (865, [r"1/\alpha = 137.035\,999\,206\,(11)"]),
]
PROVENANCE_PYP21R = [
    (2215, [r"\frac{19}{35\,n^5} - \frac{4}{15\,n^4} - \frac{1724}{1575\,n^3} + \frac{4}{15\,n^3}\bigg(\gamma + \Psi(n) - \ln\frac{n}{2}\bigg)-\frac{2}{15n^3}\ln\big[(Z\alpha)^{-2}\big]",
            r"E^{en}_{\textrm{Ue}}({\rm hydr},nS) =Z^6\bigg["]),
    (2224, [r"\bigg(\frac{19}{45}-\frac{\pi^2}{27}\bigg)\Big< Z^3\,\delta^3(r_1)+Z^3\,\delta^3(r_2)\Big>"]),
    (2203, [r"-\frac{2}{15\pi}"]),
    (2315, [r"\frac{Z^2}{\pi}\,\big< \delta^{3}(r_1)+\delta^{3}(r_2)\big>\, B_{50}"]),
    (2324, [r"\frac{Z}{\pi^2}\,\big< \delta^{3}(r_1)+\delta^{3}(r_2)\big>"]),
]


def check_provenance(path: Path, sha: str, items) -> list[str]:
    data = path.read_bytes()
    out = [f"{path.name}: sha256 {hashlib.sha256(data).hexdigest()} (expected {sha}) "
           f"{'OK' if hashlib.sha256(data).hexdigest() == sha else 'MISMATCH'}"]
    lines = data.decode("utf-8", errors="replace").splitlines()
    bad = 0
    for ln, toks in items:
        for t in toks:
            if t not in lines[ln - 1]:
                bad += 1
                out.append(f"  line {ln}: token not found: {t}")
    out.append(f"  {sum(len(t) for _, t in items)} tokens on {len(items)} lines checked, {bad} missing")
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--latex", type=Path, help="path to hea7lamb_v2.tex (PYP21 arXiv v2 source)")
    ap.add_argument("--latex-r", type=Path, help="path to hela7rad_corrected2.tex (PYP21r arXiv v2 source)")
    args = ap.parse_args()
    inp = Inputs(read_records(YAML))
    res = compute(inp)
    for line in res["report_lines"]:
        print(line)
    if args.latex:
        print("Provenance check of the transcribed formulas against the LaTeX sources:")
        for line in check_provenance(args.latex, SHA_PYP21, PROVENANCE_PYP21):
            print(line)
    if args.latex_r:
        for line in check_provenance(args.latex_r, SHA_PYP21R, PROVENANCE_PYP21R):
            print(line)
    res.pop("report_lines")
    OUT_JSON.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
