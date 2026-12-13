"""Check C8: PYP21's hydrogenic inputs, each confirmed from independent hydrogen-theory references.

Task C8 (helium/TASKS.md, `setup`; A2 section 7, row C8). PYP21 (Patkos, Yerokhin & Pachucki,
Phys. Rev. A 103, 042809 (2021), arXiv:2103.01037v2) takes five inputs from hydrogen theory:

  1. B50, the two-loop alpha^2 (Z alpha)^5 coefficient (eq:QED2, line 414);
  2. the three-loop constant in the bracket of eq:QED3 (lines 418-427), which should be C40 for S states;
  3. the one-loop (Z alpha)^6 coefficients A62, A61, A60 of the 1S self-energy, through its He+ formulas;
  4. beta = beta_1 + beta_2 + beta_3 = 27.25990948, the low-energy constant of E_L(He+) (line 686);
  5. the He+ formulas: E_SE and E_L (lines 679-684), and E_VP, E_rad2, E_rad3, which PYP21 does not
     print (E_VP comes from PYP21r lines 2215 and 2224; E_rad2 and E_rad3 from the helium formulas with
     the contact density of one 1s electron).

This script transcribes each input from the LaTeX source of PYP21 (or PYP21r) and from independent
hydrogen references, each with the line it was read from, and compares them: exactly in SymPy for
closed forms, and in ball arithmetic (python-flint arb, 200 bits) for printed decimals. It computes
no QED correction of its own and compares nothing with a helium value or with PYP21's Table 5.

Sources (arXiv LaTeX, downloaded 2026-12-13; the version is the latest on that day):
  PYP21    arXiv:2103.01037v2      hea7lamb_v2.tex
  PYP21r   arXiv:2012.00503v2      hela7rad_corrected2.tex  (Phys. Rev. A 103, 012803 (2021))
  CODATA22 arXiv:2409.03787v1      submission.tex  (Mohr, Newell, Taylor, Tiesinga, CODATA 2022,
                                   Rev. Mod. Phys. 97, 025002 (2025))
  YPP19    arXiv:1809.00462v3      Hreview7c.tex   (Yerokhin, Pachucki, Patkos, Ann. Phys. (Berlin)
                                   531, 1800324 (2019); the hydrogen review PYP21 cites)
  JCP05    arXiv:physics/0603123v1 nrqed4.tex      (Jentschura, Czarnecki, Pachucki, Phys. Rev. A 72,
                                   062102 (2005); the reference PYP21 cites for the He+ formulas)
  DMPC10   arXiv:0911.4078v3       3loopLamb110510.tex  (Dowling, Mondejar, Piclum, Czarnecki,
                                   Phys. Rev. A 81, 022509 (2010); the B50 calculation)
  MvR00    arXiv:hep-ph/9911277v2  hydrnew4.tex    (Melnikov, van Ritbergen, Phys. Rev. Lett. 84,
                                   1673 (2000); the C40 calculation)
  EGS01    arXiv:hep-ph/0002158v2  REVIEW.TEX      (Eides, Grotch, Shelyuto, Phys. Rep. 342, 63 (2001))

To re-run the source check, download into a fresh directory SRC (untrusted data; keep it apart from
this script) with the layout of SOURCES below, for example
    mkdir -p SRC/pyp21 SRC/pyp21r SRC/codata22 SRC/ypp19 SRC/jcp05 SRC/dowling10 SRC/mvr00 SRC/eides01
    curl -sL https://arxiv.org/e-print/2103.01037v2 | gunzip > SRC/pyp21/hea7lamb_v2.tex
    curl -sL https://arxiv.org/e-print/2012.00503v2 | gunzip > SRC/pyp21r/hela7rad_corrected2.tex
    curl -sL https://arxiv.org/e-print/2409.03787v1 | tar -xz -C SRC/codata22 submission.tex
    curl -sL https://arxiv.org/e-print/1809.00462v3 | gunzip > SRC/ypp19/Hreview7c.tex
    curl -sL https://arxiv.org/e-print/physics/0603123v1 | tar -xz -C SRC/jcp05 nrqed4.tex
    curl -sL https://arxiv.org/e-print/0911.4078v3 | tar -xz -C SRC/dowling10 3loopLamb110510.tex
    curl -sL https://arxiv.org/e-print/hep-ph/9911277v2 | gunzip > SRC/mvr00/hydrnew4.tex
    curl -sL https://arxiv.org/e-print/hep-ph/0002158v2 | tar -xz -C SRC/eides01 REVIEW.TEX
then run from the repository root
    python -I helium/checks/c8/c8_hydrogenic.py SRC
The script checks each file's SHA-256, then that every cited line contains the quoted text, and
reads the C40 brackets mechanically from the cited lines. Without SRC it runs the comparisons on
the transcriptions below and says that the source check was skipped. The output is committed as
c8_hydrogenic_output.txt.
"""

import hashlib
import pathlib
import re
import sys

import sympy as sp
from flint import arb, ctx
from sympy import Rational as R, log, pi, zeta

ctx.prec = 200

# ---------------------------------------------------------------------------------------------
# Sources: key -> (arXiv id, path below SRC, SHA-256 of the decompressed file)
SOURCES = {
    "PYP21": ("arXiv:2103.01037v2", "pyp21/hea7lamb_v2.tex",
              "df23ca822e693bfae9ecccf49bd80f2bc1f6a1d2e10a4680ffe38ed1b5ddf49e"),
    "PYP21r": ("arXiv:2012.00503v2", "pyp21r/hela7rad_corrected2.tex",
               "818a6e37a35c5917e5b1de6cb6c4c75a13c01611925d6c368b3132b3509b59d4"),
    "CODATA22": ("arXiv:2409.03787v1", "codata22/submission.tex",
                 "5d61e7241dbc7dfd49f8f8b9ffcde070cd52bb693681466d17e849847c10df34"),
    "YPP19": ("arXiv:1809.00462v3", "ypp19/Hreview7c.tex",
              "493f01d8c0700f437a661e80a861ce5960f33ad6d99662cc4322207446dc000d"),
    "JCP05": ("arXiv:physics/0603123v1", "jcp05/nrqed4.tex",
              "9004ca20a063235513619f2c54461922b94936b0c6b7d5ff9d3f66b5fd5adef0"),
    "DMPC10": ("arXiv:0911.4078v3", "dowling10/3loopLamb110510.tex",
               "96b8e246447cfd166bf3722ce6d391651b8e36a876b5d583af4f65347700b389"),
    "MvR00": ("arXiv:hep-ph/9911277v2", "mvr00/hydrnew4.tex",
              "2710fec1b427ef3b310735f07c850930915fff4c318764a7adf6c711d482a0e5"),
    "EGS01": ("arXiv:hep-ph/0002158v2", "eides01/REVIEW.TEX",
              "20d0bd00ebab63baa44e0455b5406179f2792e8b11391815e66f46ffd3dd0f6f"),
}

# Every transcription below cites (source, line, text that must appear on that line). Whitespace
# is ignored in the comparison.
QUOTES = [
    # PYP21: the inputs as used
    ("PYP21", 412, r"E^{(7)}_{\rm rad2} = \frac{Z^2}{2\pi^2}\,Q_1\, B_{50}"),
    ("PYP21", 414, r"$B_{50} = -21.554\,47\,(13)$"),
    ("PYP21", 415, r"\cite{yerokhin:18:hydr}"),
    ("PYP21", 418, r"E^{(7)}_{\rm rad3} = &\ \frac{Z}{2\pi^3}\,Q_1\,"),
    ("PYP21", 429, r"a_4 = \sum_{n=1}^\infty 1/(2^n\,n^4) = 0.517\,479\,061\dots"),
    ("PYP21", 679, r"E^{(7)}_{\rm SE}({\rm He}^+,1S)  = &\ \frac{Z^6}{\pi}\biggl\{"),
    ("PYP21", 680, r"-\frac{121}{60}+\frac{5}{2}\, \zeta(3)-\frac{5}{18}\, \pi^2-\frac{61}{90}\, \ln2"),
    ("PYP21", 681, r"-3\, \ln^2 2 +\ln(Z\,\alpha)\, \bigg[\frac{163}{30}-4\,\ln(2\,\Lambda)\bigg]"),
    ("PYP21", 682, r"-\frac{5}{3}\,\ln\Lambda-\frac{22}{3}\, \ln 2\, \ln\Lambda+\ln^2\Lambda\biggr\}"),
    ("PYP21", 684, r"\beta + \biggl(\frac{5}{3} + \frac{22}{3}\,\ln2\biggr) \ln\biggl[\frac{\Lambda}{(Z\,\alpha)^2}\biggr]"),
    ("PYP21", 684, r"- \ln^2\biggl[\frac{\Lambda}{(Z\,\alpha)^2}\biggr] \biggr\}"),
    ("PYP21", 686, r"where $\beta = \beta_1+\beta_2+\beta_3 = 27.25990948$ and $Z=2$"),
    ("PYP21", 677, r"Refs.~\cite{pachucki:93,jentschura:05:sese}"),
    ("PYP21", 754, r"$Q_1 $ & $4 \pi \delta^3 (r_1)$"),
    ("PYP21", 389, r"E_\textrm{VP}^{(7)} &=& \frac{1}{\pi}\bigg\{\frac{8}{15} E_0 E^{(4)}  + \bigg(-\frac{E_0}{105} + \frac{137}{1050}Z^2 - \frac{\pi^2}{54} Z^2 - \frac{1}{15} Q_7-\frac{1}{15}Z^2\,\ln\alpha^{-2}\bigg) Z\, Q_1"),
    ("PYP21r", 2203, r"\frac{2}{15\pi}"),
    ("CODATA22", 1785, r"-{{100\,{a_4}}\over{3}}+{{215\,\zeta(5)}\over{24}}"),
    ("CODATA22", 1795, r"\bigg] \frac{m_{\rm e}}{m_{\rm r}}\,"),
    ("CODATA22", 1796, r"\frac{1 - \delta_{\ell0}}{\kappa(2\ell+1)}"),
    ("CODATA22", 1799, r"where $a_4 = \sum_{n=1}^\infty 1/(2^n\,n^4) = 0.517\,479\,061\dots$."),
    ("CODATA22", 2962, r"A_1^{(6)} &=&  1.181\,241\,456\,587\ldots\, ,  \label{eq:a16}"),
    ("EGS01", 1899, r"+0.417~504\ldots\left(\frac{\alpha}{\pi}\right)^2\right\}"),
    ("EGS01", 2789, r"\subsubsection{Total Correction of Order $\alpha^2(Z\alpha)^5\lowercase{m}$}"),
    ("EGS01", 2807, r"=-6.862(1)\;\frac{\alpha^2\left(Z\alpha\right)^5}{\pi"),
    ("YPP19", 252, r"in Table~\ref{tab:qed1:ho}. Results for $Z=0$ correspond to the coefficient $A_{60}$; they were"),
    ("YPP19", 253, r"taken from Ref.~\cite{jentschura:05:sese}."),
    # PYP21r: hydrogenic vacuum polarization, nS
    ("PYP21r", 2215, r"E^{en}_{\textrm{Ue}}({\rm hydr},nS) =Z^6\bigg[\frac{19}{35\,n^5} - \frac{4}{15\,n^4} - \frac{1724}{1575\,n^3} + \frac{4}{15\,n^3}\bigg(\gamma + \Psi(n) - \ln\frac{n}{2}\bigg)-\frac{2}{15n^3}\ln\big[(Z\alpha)^{-2}\big]\bigg]"),
    ("PYP21r", 2224, r"E_{\textrm{WK}}^{en} = \bigg(\frac{19}{45}-\frac{\pi^2}{27}\bigg)\Big< Z^3\,\delta^3(r_1)+Z^3\,\delta^3(r_2)\Big>"),
    # PYP21r: the Uehling term in momentum space (A2 row VP1)
    ("PYP21r", 2053, r"\frac{g_{\mu\nu}}{q_0^2-q^2}\to\frac{g_{\mu\nu}}{q_0^2-q^2}\,\big[1-\omega\big(q_0^2-q^2\big)\big]"),
    ("PYP21r", 2057, r"\omega\big(q^2\big) &=& \frac{\alpha}{\pi}\, q^2\int_4^\infty d(k^2)\frac{1}{k^2(k^2-q^2)}u(k^2)"),
    ("PYP21r", 2061, r"u(k^2)=\frac13\sqrt{1-\frac{4}{k^2}}\bigg(1+\frac{2}{k^2}\bigg)"),
    ("PYP21r", 2066, r"\frac{\alpha}{15\pi}\,q^2+\frac{\alpha}{140\pi}\,q^4+\cdots"),
    ("PYP21r", 2072, r"\delta V^{(1)} &=& -\frac{4\,\alpha^2}{15}Z\,\delta^d(r_1) + (1\leftrightarrow2)"),
    ("PYP21r", 2073, r"\delta V^{(2)} &=& -\frac{\alpha^2}{35}\vec\nabla^2 Z\,\delta^d(r_1) + (1\leftrightarrow2)"),
    ("EGS01", 981, r"\frac{\alpha}{15\pi m^2}\Delta V"),
    ("EGS01", 982, r"=-\frac{4}{15}\frac{\alpha(Z\alpha)}{m^2}\delta({\bf r}),"),
    # CODATA 2022 (Sec. on the hydrogen theory)
    ("CODATA22", 1399, r"E_{\rm SE}^{(2)} = \frac{\alpha}{\rmpi}{(Z\alpha)^4\over n^3}"),
    ("CODATA22", 1409, r"+\left(Z\alpha\right)^2\!\big[A_{62}{\cal L}^2"),
    ("CODATA22", 1414, r"${\cal L} = \ln{[(m_{\rm e}/m_{\rm r})(Z\alpha)^{-2}]}$"),
    ("CODATA22", 1425, r"&&A_{62} = - \delta_{\ell0} ,"),
    ("CODATA22", 1427, r"&&A_{61} = \left[4\left(1 + \frac{1}{2} + \cdots + \frac{1}{n}\right)"),
    ("CODATA22", 1428, r"+{28\over3}\ln{2}-4\ln{n}\right."),
    ("CODATA22", 1430, r"&&\quad\left.-{601\over180} - {77\over 45n^2}\right]\delta_{\ell0}"),
    ("CODATA22", 1475, r"E_{\rm VP}^{(2)} = {\alpha\over\rmpi}{(Z\alpha)^4\over n^3}"),
    ("CODATA22", 1489, r"+(Z\alpha)^2\big[V_{61}{\cal L}"),
    ("CODATA22", 1493, r"(Z\alpha)^2 G_{\rm VP}^{({\rm R})}(Z\alpha)"),
    ("CODATA22", 1501, r"V_{61} &=& -\frac{2}{15} \, \delta_{\ell0} \,."),
    ("CODATA22", 1506, r"G_{\rm VP}^{\rm (R)}(Z\alpha) &=& \frac{19}{45}"),
    ("CODATA22", 1507, r"- \frac{\rmpi^2}{27}"),
    ("CODATA22", 1563, r"E^{(4)} &=& \left({\alpha\over\rmpi}\right)^2 {(Z\alpha)^4\over n^3}"),
    ("CODATA22", 1571, r"B_{40} + Z\alpha\,B_{50}"),
    ("CODATA22", 1590, r"&&B_{50} = -21.554\,47(13)\,\delta_{\ell0} \,, \\"),
    ("CODATA22", 1753, r"E^{(6)} &=& \left({\alpha\over\rmpi}\right)^3 {(Z\alpha)^4\over n^3}"),
    ("CODATA22", 1761, r"C_{40} + Z\alpha\,C_{50}"),
    ("CODATA22", 1770, r"C_{40} &=& \bigg["),
    ("CODATA22", 1782, r"\bigg] \delta_{\ell0}"),
    # YPP19
    ("YPP19", 233, r"E_{\rm QED1 } = &\ \frac{\alpha}{\pi}\, \frac{(\Za)^4}{n^3}"),
    ("YPP19", 245, r"+ (\Za)^2\,\biggl[L^2\,A_{62} + L\,A_{61}+ G_{\rm SE,pnt}(\Za)\biggr]"),
    ("YPP19", 247, r"$G_{\rm SE }(\Za) = A_{60} + \ldots$"),
    ("YPP19", 261, r"\biggl[-\frac{2}{15} L\, \delta_{\ell0}"),
    ("YPP19", 273, r"&G_{\rm Ueh}(Z = 0, 1S) = \frac{4}{15} \Big(\ln 2 - \frac{1289}{420}\Big)\,,\\"),
    ("YPP19", 274, r"&G_{\rm Ueh}(Z = 0, 2S) = -\frac{743}{900} \,,\\"),
    ("YPP19", 276, r"&G_{\rm WK}(Z = 0) = \Big(\frac{19}{45} - \frac{\pi^2}{27}\Big)\,\delta_{\ell0}\,."),
    ("YPP19", 312, r"$A_{62}$  & $-\delta_{\ell0}$ & $-1$ & $-1$ & $0$\\"),
    ("YPP19", 314, r"$A_{61}$  & $ 4 \Bigl(\frac{4}{3}\ln 2 + \ln \frac{2}{n} +\psi(n+1)-\psi(1) - \frac{601}{720} -"),
    ("YPP19", 315, r"\frac{77}{180n^2}\Bigr)\delta_{\ell0}$"),
    ("YPP19", 316, r"& \ \ \ 5.419\,373\,685 &"),
    ("YPP19", 338, r"0   & -30.924\,149\,46\,(1)&"),
    ("YPP19", 370, r"E_{\rm QED2} = \left(\frac{\alpha}{\pi}\right)^2\, \frac{(\Za)^4}{n^3}"),
    ("YPP19", 515, r"$B_{50}$  &    unknown"),
    ("YPP19", 516, r"& $-24.265\,06\,(13)$  &"),
    ("YPP19", 556, r"$B_{50}$  &   unknown"),
    ("YPP19", 557, r"& $1.305\,370$ &"),
    ("YPP19", 579, r"$B_{50}$  & $\Big( \frac{7421-2625\pi}{6615} + \frac{52}{63}\ln2\Big)\,\pi\,\delta_{\ell0}$"),
    ("YPP19", 580, r"& $1.405241$ &"),
    ("YPP19", 637, r"E_{\rm QED3} = &\ \left({\alpha\over\pi}\right)^3 {(Z\alpha)^4\over n^3}"),
    ("YPP19", 647, r"C_{40} &=&"),
    ("YPP19", 653, r"\bigg] \delta_{\ell0} \nonumber\\"),
    # JCP05 Table I (label table1), the n = 1 row
    ("JCP05", 1223, r"The results for $A_{60}(1S)$ and $A_{60}(2S)$ are obtained here with"),
    ("JCP05", 1230, r"We have $A_{60}(nS) = {\cal L}(nS) + {\cal H}(nS)$ and"),
    ("JCP05", 1231, r"recall that ${\cal L} = \sum_{i=1}^3 \beta_i$."),
    ("JCP05", 1244, r"1 &  -3.268\,213\,21(1) & -40.647\,026\,69(1) &  16.655\,330\,43(1) & -27.259\,909\,48(1) &  -3.664\,239\,98 & -30.924\,149\,46(1) \\"),
    # DMPC10
    ("DMPC10", 263, r"\delta E_{vac.} & = & \frac{\al^{2}(Z\al)^{5}}{\pi"),
    ("DMPC10", 264, r"n^{3}}\lp\frac{\mu}{m}\rp^{3}m\,[0.86281422(3)]\,,\label{vac}\\"),
    ("DMPC10", 266, r"n^{3}}\lp\frac{\mu}{m}\rp^{3}m\,[-7.72381(4)]\,.\label{as}"),
    ("DMPC10", 278, r"\delta E=\frac{\al^{2}(Z\al)^{5}}{\pi"),
    ("DMPC10", 279, r"n^{3}}\lp\frac{\mu}{m}\rp^{3}m\,[-6.86100(4)]\,,\label{total}"),
    # MvR00
    ("MvR00", 146, r"+\frac {m \alpha^2 (Z\alpha)^4}{\pi^2 n^3}"),
    ("MvR00", 149, r"+ (Z\alpha) B_{50} \right )"),
    ("MvR00", 152, r"+ \frac {m \alpha^3 (Z\alpha)^4} {\pi^3 n^3}"),
    ("MvR00", 444, r"$C_{40}$ for the S-levels:"),
    ("MvR00", 457, r"\approx"),
    ("MvR00", 458, r"0.417508,"),
    ("MvR00", 463, r"\frac {m \alpha^7}{n^3 \pi^3}"),
    # EGS01
    ("EGS01", 3206, r"\Delta E_{non-log}(1S)= -30.924~15~(1)~"),
    ("EGS01", 3207, r"\frac{\alpha(Z\alpha)^6}{\pi }\left(\frac{m_r}{m}\right)^3\:{m},"),
    ("EGS01", 3442, r"\Delta E_{log}(nS)=-\frac{2}{15}\frac{\alpha(Z\alpha)^6}{\pi"),
    ("EGS01", 3461, r"E(1S)=\frac{1}{15}\left[-\frac{1}{2}\ln[\frac{m(Z\alpha)^{-2}}{m_r}]"),
    ("EGS01", 3462, r"+\ln2-\frac{1289}{420}\right]"),
    ("EGS01", 3463, r"\frac{4\alpha(Z\alpha)^6}{\pi }\left(\frac{m_r}{m}\right)^3m,"),
    ("EGS01", 3466, r"\Delta E(2S)=\frac{1}{15}\left[-\frac{1}{2}\ln[\frac{m(Z\alpha)^{-2}}{m_r}]"),
    ("EGS01", 3467, r"-\frac{743}{240}\right]"),
    ("EGS01", 3468, r"\frac{4\alpha(Z\alpha)^6}{8\pi }\left(\frac{m_r}{m}\right)^3m."),
    ("EGS01", 3530, r"E=\left(\frac{19}{45}-\frac{\pi^2}{27}\right)"),
    ("EGS01", 3531, r"\frac{\alpha(Z\alpha)^6}{\pi n^3}\left(\frac{m_r}{m}\right)^3m\:\delta_{l0},"),
]

# The C40 brackets: (source, first line, last line). The text between `C40_START` and the closing
# bracket (or the "\approx" in MvR00) is converted to SymPy mechanically by `latex_bracket`.
C40_SPANS = {
    "PYP21": (419, 427),
    "CODATA22": (1771, 1781),
    "YPP19": (648, 652),
    "MvR00": (447, 457),
}
C40_LNE0_SPAN = ("CODATA22", 1785, 1794)   # the l != 0 bracket (spin-orbit / magnetic-moment part)

# ---------------------------------------------------------------------------------------------
# Symbols. a4 = Li_4(1/2) (defined at PYP21 line 429 and CODATA22 line 1799).
a4 = sp.Symbol("a4")
ln2 = log(2)
Lsym = sp.Symbol("L")          # L = ln[(Z alpha)^-2] (infinite nuclear mass)
lnZa, lnLam, beta = sp.symbols("lnZa lnLam beta")
n = sp.Symbol("n", positive=True, integer=True)

# ---------------------------------------------------------------------------------------------
# Hand transcriptions (my reading of each cited line).

# PYP21 line 414 and CODATA22 line 1590: B50 as printed (value, uncertainty).
B50_PYP21 = ("-21.55447", "0.00013")
B50_CODATA22 = ("-21.55447", "0.00013")
# DMPC10 lines 263-266 and 278-279, in units alpha^2 (Z alpha)^5 / (pi n^3) m:
DMPC10_VAC = ("0.86281422", "0.00000003")
DMPC10_AS = ("-7.72381", "0.00004")
DMPC10_TOTAL = ("-6.86100", "0.00004")
# YPP19 Table tab:twoloop: B50 by diagram class (lines 516, 557, 579-580).
YPP19_B50_SESE = ("-24.26506", "0.00013")
YPP19_B50_SEVP = "1.305370"          # printed without uncertainty
YPP19_B50_VPVP_EXACT = (R(7421, 6615) - R(2625, 6615) * pi + R(52, 63) * ln2) * pi
YPP19_B50_VPVP_PRINTED = "1.405241"

# C40, CODATA22 lines 1770-1782 (S states), read by hand term by term.
C40_CODATA22_HAND = (
    -R(568, 9) * a4 + R(85, 24) * zeta(5) - R(121, 72) * pi**2 * zeta(3) - R(84071, 2304) * zeta(3)
    - R(71, 27) * ln2**4 - R(239, 135) * pi**2 * ln2**2 + R(4787, 108) * pi**2 * ln2
    + R(1591, 3240) * pi**4 - R(252251, 9720) * pi**2 + R(679441, 93312)
)
MVR00_C40_DECIMAL = "0.417508"       # MvR00 line 458, printed as "\approx 0.417508"
EGS01_C40_DECIMAL = "0.417504"       # EGS01 line 1899, printed as "0.417 504..." (truncated or rounded)
# CODATA22 lines 1784-1794: the l != 0 bracket of C40, read by hand.
C40_LNE0_CODATA22_HAND = (
    -R(100, 3) * a4 + R(215, 24) * zeta(5) - R(83, 72) * pi**2 * zeta(3) - R(139, 18) * zeta(3)
    - R(25, 18) * ln2**4 + R(25, 18) * pi**2 * ln2**2 + R(298, 9) * pi**2 * ln2
    + R(239, 2160) * pi**4 - R(17101, 810) * pi**2 - R(28259, 5184)
)
A16_CODATA22 = "1.181241456587"     # CODATA22 line 2962: three-loop electron g-2 coefficient A_1^(6)
EGS01_B50_TOTAL = ("-6.862", "0.001")  # EGS01 line 2807, units alpha^2 (Z alpha)^5 / (pi n^3) m (older value)

# PYP21 lines 679-684, He+ (1S). ln(Z alpha) = lnZa, ln(Lambda) = lnLam, ln(2 Lambda) = ln 2 + lnLam.
Zs = sp.Symbol("Z")
HEP_SE = Zs**6 / pi * (
    -R(121, 60) + R(5, 2) * zeta(3) - R(5, 18) * pi**2 - R(61, 90) * ln2
    - 3 * ln2**2 + lnZa * (R(163, 30) - 4 * (ln2 + lnLam))
    - R(5, 3) * lnLam - R(22, 3) * ln2 * lnLam + lnLam**2
)
HEP_L = Zs**6 / pi * (
    beta + (R(5, 3) + R(22, 3) * ln2) * (lnLam - 2 * lnZa) - (lnLam - 2 * lnZa)**2
)
BETA_PYP21 = "27.25990948"           # PYP21 line 686, printed with no uncertainty

# CODATA22 lines 1425-1431: A62 and A61 for l = 0, general n.
A62_CODATA22 = -1
A61_CODATA22 = (4 * sp.harmonic(n) + R(28, 3) * ln2 - 4 * log(n) - R(601, 180) - R(77, 45) / n**2)
# YPP19 Table tab:se (lines 312-316): A62 = -1; A61 for l = 0, and the printed 1S value.
A62_YPP19 = -1
A61_YPP19 = 4 * (R(4, 3) * ln2 + log(2 / n) + sp.polygamma(0, n + 1) - sp.polygamma(0, 1)
                 - R(601, 720) - R(77, 180) / n**2)
A61_YPP19_1S_PRINTED = "5.419373685"
# A60(1S): JCP05 line 1244; YPP19 line 338 (Z = 0 limit of G_SE); EGS01 line 3206.
A60_JCP05 = ("-30.92414946", "0.00000001")
A60_YPP19 = ("-30.92414946", "0.00000001")
A60_EGS01 = ("-30.92415", "0.00001")
# JCP05 line 1244: beta_1, beta_2, beta_3, L(1S) = sum beta_i, H(1S).
JCP05_BETA = [("-3.26821321", "0.00000001"), ("-40.64702669", "0.00000001"), ("16.65533043", "0.00000001")]
JCP05_LCAL = ("-27.25990948", "0.00000001")
JCP05_HCAL = "-3.66423998"           # printed without uncertainty

# PYP21r line 2215 (hydrogenic Uehling term, nS), in units alpha^7 m as printed (no 1/pi):
UE_PYP21R_PRINTED = Zs**6 * (
    R(19, 35) / n**5 - R(4, 15) / n**4 - R(1724, 1575) / n**3
    + R(4, 15) / n**3 * (sp.EulerGamma + sp.polygamma(0, n) - log(n / 2)) - R(2, 15) / n**3 * Lsym
)
# PYP21r line 2224 (Wichmann-Kroll), with <delta^3(r)> = Z^3/(pi n^3) for one nS electron:
WK_PYP21R = (R(19, 45) - pi**2 / 27) * Zs**3 * Zs**3 / (pi * n**3)
# Coefficients of alpha (Z alpha)^6 / (pi n^3) m for l = 0 (CODATA22 V61, G_VP^(R) leading term;
# YPP19 eq:vp:za and lines 273-276; EGS01 lines 3442, 3461-3468, 3530-3531):
V61_CODATA22 = -R(2, 15)
WK_CODATA22 = R(19, 45) - pi**2 / 27
V61_YPP19 = -R(2, 15)
V60_1S_YPP19 = R(4, 15) * (ln2 - R(1289, 420))
V60_2S_YPP19 = -R(743, 900)
WK_YPP19 = R(19, 45) - pi**2 / 27
V61_EGS01 = -R(2, 15)
# EGS01 (1S): (1/15)[-(1/2) L + ln 2 - 1289/420] * 4; (2S): (1/15)[-(1/2) L - 743/240] * 4/8 * 2^3
VP_1S_EGS01 = R(1, 15) * (-R(1, 2) * Lsym + ln2 - R(1289, 420)) * 4
VP_2S_EGS01 = R(1, 15) * (-R(1, 2) * Lsym - R(743, 240)) * 4 / 8 * 8
WK_EGS01 = R(19, 45) - pi**2 / 27


# ---------------------------------------------------------------------------------------------
# Helpers.

def ball(value, rad=None):
    """arb ball for a printed decimal: the given radius, or half a unit of the last digit."""
    if rad is None:
        decimals = len(value.split(".")[1]) if "." in value else 0
        rad = "5e-%d" % (decimals + 1)
    return arb(value, rad)


def to_arb(expr):
    """Evaluate a constant SymPy expression in arb ball arithmetic (a4 = Li_4(1/2))."""
    expr = sp.sympify(expr)
    if expr == a4:
        return arb(0.5).polylog(4)
    if isinstance(expr, sp.Integer):
        return arb(int(expr))
    if isinstance(expr, sp.Rational):
        return arb(int(expr.p)) / int(expr.q)
    if expr == sp.pi:
        return arb.pi()
    if expr == sp.EulerGamma:
        return arb.const_euler()
    if isinstance(expr, sp.Add):
        out = arb(0)
        for t in expr.args:
            out += to_arb(t)
        return out
    if isinstance(expr, sp.Mul):
        out = arb(1)
        for t in expr.args:
            out *= to_arb(t)
        return out
    if isinstance(expr, sp.Pow) and expr.exp.is_Integer:
        b, k = to_arb(expr.base), int(expr.exp)
        return b**k if k >= 0 else arb(1) / b**(-k)
    if isinstance(expr, sp.log):
        return to_arb(expr.args[0]).log()
    if isinstance(expr, sp.zeta):
        return arb(int(expr.args[0])).zeta()
    raise ValueError("cannot evaluate %r" % (expr,))


def overlaps(x, y):
    return x.overlaps(y)


def fmt(x, digits=12):
    return x.str(digits, radius=False)


def rounds_to(x, printed):
    """True if every value in ball x rounds to the printed decimal (half-unit window, inclusive)."""
    return ball(printed).contains(x)


def norm(s):
    return re.sub(r"\s+", "", s)


# Mechanical reading of a C40 bracket: fixed text rules, no judgment per term.
def latex_bracket(text):
    t = text
    t = re.sub(r"\\approx.*", "", t, flags=re.S)
    for junk in [r"\nonumber", r"\hspace*{-5ex}", "\\\\", "&", r"\bigg[", r"\bigg]", r"\ "]:
        t = t.replace(junk, " ")
    t = t.replace(r"\rmpi", r"\pi").replace(r"{\rm a_4}", "a4").replace("{a_4}", "a4").replace("a_4", "a4")
    t = t.replace(r"\log", r"\ln").replace(r"\,", "")
    t = re.sub(r"\\zeta\s*_\s*(\d)", r"zeta(\1)", t)
    t = re.sub(r"\\zeta\s*\((\d)\)", r"zeta(\1)", t)
    t = re.sub(r"\\ln\s*\^\s*\{?(\d)\}?\s*2", r"(log(2)**\1)", t)
    t = re.sub(r"\\ln\s*2", "log(2)", t)
    t = re.sub(r"\\pi\s*\^\s*\{?(\d)\}?", r"(pi**\1)", t)
    t = re.sub(r"\\pi", "pi", t)
    # fractions: \frac {A}{B}, {{A}\over{B}}, {A\over B}
    t = re.sub(r"\\frac\s*\{([^{}]*)\}\s*\{([^{}]*)\}", r"((\1)/(\2))", t)
    t = re.sub(r"\{\{([^{}]*(?:\([^()]*\))?[^{}]*)\}\\over\{([^{}]*)\}\}", r"((\1)/(\2))", t)
    t = re.sub(r"\{([^{}]*)\\over([^{}]*)\}", r"((\1)/(\2))", t)
    t = t.replace(" ", "").replace("\n", "").rstrip(",.")   # end-of-equation punctuation
    # implicit products: a number or ')' followed by a letter or '('
    t = re.sub(r"(\d)(?=[a-z(])", r"\1*", t)
    t = re.sub(r"\)(?=[0-9a-z(])", r")*", t)
    t = re.sub(r"(zeta\(\d\))(?=[a-z(0-9])", r"\1*", t)
    return sp.sympify(t, locals={"a4": a4, "pi": sp.pi, "log": sp.log, "zeta": sp.zeta})


# ---------------------------------------------------------------------------------------------

def check_sources(srcdir, out):
    """SHA-256 of each file, every quote on its line, and the mechanical C40 readings."""
    root = pathlib.Path(srcdir)
    lines = {}
    for key, (arx, rel, sha) in SOURCES.items():
        data = (root / rel).read_bytes()
        got = hashlib.sha256(data).hexdigest()
        assert got == sha, "%s: SHA-256 %s, expected %s" % (key, got, sha)
        lines[key] = data.decode("utf-8", errors="replace").splitlines()
    out.append("Source files: %d, SHA-256 confirmed." % len(SOURCES))
    bad = [(k, ln, q) for (k, ln, q) in QUOTES if norm(q) not in norm(lines[k][ln - 1])]
    for k, ln, q in bad:
        out.append("  QUOTE NOT FOUND: %s line %d: %s" % (k, ln, q))
        print("QUOTE NOT FOUND: %s line %d: %s\n  line reads: %s" % (k, ln, q, lines[k][ln - 1]), file=sys.stderr)
    assert not bad, "%d quotes not found" % len(bad)
    out.append("Cited lines: %d quotes, all found on their lines." % len(QUOTES))
    brackets = {}
    for key, (a, b) in C40_SPANS.items():
        text = "\n".join(lines[key][a - 1:b])
        brackets[key] = latex_bracket(text)
    key, a, b = C40_LNE0_SPAN
    lne0 = latex_bracket("\n".join(lines[key][a - 1:b]))
    return brackets, lne0


def main(argv):
    out = []
    out.append("Check C8: PYP21's hydrogenic inputs against independent hydrogen references.")
    out.append("No QED correction is computed; nothing is compared with a helium value or with PYP21 Table 5.")
    out.append("")
    brackets = None
    lines_c40_lne0 = None
    if len(argv) > 1:
        brackets, lines_c40_lne0 = check_sources(argv[1], out)
    else:
        out.append("Source check SKIPPED (no source directory given): comparisons use the transcriptions only.")
    out.append("")
    results = {}

    # ---------------------------------------------------------------- 1. B50
    out.append("1. B50 (two-loop, alpha^2 (Z alpha)^5, S states)")
    b_pyp = ball(*B50_PYP21)
    b_cod = ball(*B50_CODATA22)
    same = B50_PYP21 == B50_CODATA22
    out.append("   PYP21 line 414: %s(%s); CODATA22 line 1590: %s(%s); identical: %s"
               % (B50_PYP21[0], B50_PYP21[1], B50_CODATA22[0], B50_CODATA22[1], same))
    pi_ = arb.pi()
    tot_mid = arb(DMPC10_TOTAL[0]) * pi_
    tot_unc = arb(DMPC10_TOTAL[1]) * pi_
    dm_round = rounds_to(tot_mid, B50_PYP21[0])
    out.append("   DMPC10 eq. (total), line 279: -6.86100(4) x pi = %s, uncertainty x pi = %s"
               % (fmt(tot_mid, 10), fmt(tot_unc, 3)))
    out.append("     rounds to PYP21's -21.55447: %s; uncertainty rounds to 0.00013: %s"
               % (dm_round, rounds_to(tot_unc, "0.00013")))
    parts = (ball(*DMPC10_VAC) + ball(*DMPC10_AS)) * pi_
    d_parts = parts.mid() - arb(B50_PYP21[0])
    parts_ok = overlaps(parts, b_pyp) and bool(abs(d_parts) < arb(B50_PYP21[1]))
    out.append("   DMPC10 eqs. (vac) + (as), lines 264, 266: (0.86281422(3) - 7.72381(4)) x pi = %s +- %s"
               % (fmt(parts.mid(), 10), fmt(arb(parts.rad()), 3)))
    out.append("     central value minus PYP21's: %s; within PYP21's +-0.00013: %s"
               % (fmt(d_parts, 3), parts_ok))
    vpvp = to_arb(YPP19_B50_VPVP_EXACT)
    out.append("   YPP19 Table tab:twoloop: VPVP closed form (line 579) = %s; printed 1.405241 (line 580): %s"
               % (fmt(vpvp, 10), rounds_to(vpvp, YPP19_B50_VPVP_PRINTED)))
    ysum = ball(*YPP19_B50_SESE) + ball(YPP19_B50_SEVP) + ball(YPP19_B50_VPVP_PRINTED)
    d_y = ysum.mid() - arb(B50_PYP21[0])
    ysum_ok = overlaps(ysum, b_pyp) and bool(abs(d_y) < arb(B50_PYP21[1]))
    out.append("     SESE + SEVP + VPVP (lines 516, 557, 580) = %s +- %s; central value minus PYP21's: %s;"
               " within +-0.00013: %s" % (fmt(ysum.mid(), 10), fmt(arb(ysum.rad()), 3), fmt(d_y, 3), ysum_ok))
    y_vac = ball(YPP19_B50_SEVP) + ball(YPP19_B50_VPVP_PRINTED)
    out.append("     YPP19 SEVP + VPVP vs DMPC10 (vac) x pi: %s vs %s, overlap: %s"
               % (fmt(y_vac.mid(), 8), fmt((ball(*DMPC10_VAC) * pi_).mid(), 8), overlaps(y_vac, ball(*DMPC10_VAC) * pi_)))
    out.append("     YPP19 SESE vs DMPC10 (as) x pi: %s vs %s, overlap: %s"
               % (fmt(ball(*YPP19_B50_SESE).mid(), 8), fmt((ball(*DMPC10_AS) * pi_).mid(), 8),
                  overlaps(ball(*YPP19_B50_SESE), ball(*DMPC10_AS) * pi_)))
    egs = ball(*EGS01_B50_TOTAL) * pi_
    sig = abs(egs.mid() - arb(B50_PYP21[0])) / arb(egs.rad())
    out.append("   EGS01 line 2807 (older total, Pachucki 1994 and Eides-Shelyuto 1995): -6.862(1) x pi = %s +- %s;"
               % (fmt(egs.mid(), 8), fmt(arb(egs.rad()), 2)))
    out.append("     it lies %s times its own uncertainty from PYP21's value (information only; DMPC10 improved on it)"
               % fmt(sig, 2))
    b50_ok = same and dm_round and rounds_to(tot_unc, "0.00013") and parts_ok and ysum_ok \
        and rounds_to(vpvp, YPP19_B50_VPVP_PRINTED) \
        and overlaps(y_vac, ball(*DMPC10_VAC) * pi_) and overlaps(ball(*YPP19_B50_SESE), ball(*DMPC10_AS) * pi_)
    results["B50"] = b50_ok
    out.append("   Verdict B50: %s" % ("MATCH" if b50_ok else "DIFFERENCE"))
    out.append("")

    # ---------------------------------------------------------------- 2. C40
    out.append("2. Three-loop bracket of PYP21 eq:QED3 against C40 (alpha^3 (Z alpha)^4, S states)")
    if brackets is not None:
        for key, expr in brackets.items():
            d = sp.expand(expr - C40_CODATA22_HAND)
            out.append("   mechanical reading of %s lines %d-%d minus hand reading of CODATA22: %s"
                       % (key, C40_SPANS[key][0], C40_SPANS[key][1], d))
        c40_same = all(sp.expand(e - C40_CODATA22_HAND) == 0 for e in brackets.values())
        nterms = {k: len(sp.Add.make_args(sp.expand(e))) for k, e in brackets.items()}
        out.append("   terms per reading: %s" % nterms)
    else:
        c40_same = None
        out.append("   (mechanical readings need the sources; skipped)")
    c40 = to_arb(C40_CODATA22_HAND)
    out.append("   C40 = %s" % c40.str(15))
    egs_dec = arb(EGS01_C40_DECIMAL)
    egs_dec_ok = bool(abs(c40 - egs_dec) < arb("1e-6"))
    out.append("   EGS01 line 1899 prints '0.417 504...': agrees with the closed form to its 6 digits: %s" % egs_dec_ok)
    mvr = arb(MVR00_C40_DECIMAL)
    mvr_diff = c40 - mvr
    mvr_differs = not bool(abs(mvr_diff) < arb("5e-7"))
    out.append("   MvR00 line 458 prints 'approx 0.417508'; closed form minus 0.417508 = %s. Documented difference:"
               % mvr_diff.str(3))
    out.append("     MvR00's decimal, not its formula (the closed form rounds to %s, as EGS01 prints)"
               % c40.str(6, radius=False))
    # Normalization: the contact-density rule of PYP21 lines 406-410 applied to one nS electron.
    Q1sum = sp.Symbol("S4pd")     # sum_a <4 pi delta^3(r_a)>; helium: 2 Q1; one nS electron: 4 Z^3 / n^3
    B, C = sp.symbols("B C")
    rad2 = Zs**2 / (2 * pi**2) * (Q1sum / 2) * B
    rad3 = Zs / (2 * pi**3) * (Q1sum / 2) * C
    hyd = {Q1sum: 4 * Zs**3 / n**3}
    n2 = sp.simplify(rad2.subs(hyd) - Zs**5 * B / (pi**2 * n**3)) == 0
    n3 = sp.simplify(rad3.subs(hyd) - Zs**4 * C / (pi**3 * n**3)) == 0
    out.append("   Normalization: PYP21 eq:QED2 and eq:QED3 with Q1 -> half the contact density of one nS")
    out.append("     electron (4 Z^3/n^3) give Z^5 B50/(pi^2 n^3) and Z^4 C40/(pi^3 n^3), i.e. CODATA22's")
    out.append("     (alpha/pi)^2 (Z alpha)^5/n^3 B50 and (alpha/pi)^3 (Z alpha)^4/n^3 C40: %s, %s" % (n2, n3))
    # The l != 0 part of C40 (CODATA22 lines 1783-1795, proportional to 1/(kappa (2l+1))) is a spin-orbit
    # term. PYP21 keeps only the contact (delta_l0) part, also for the 2^3P centroid. Over a fine-structure
    # centroid a spin-orbit term averages to zero: hydrogen sum_j (2j+1)/kappa, and helium 2^3P
    # sum_J (2J+1) <L.S>_J with L = S = 1.
    lne0 = to_arb(C40_LNE0_CODATA22_HAND)
    a16 = ball(A16_CODATA22)
    lne0_ok = overlaps(lne0, -a16)
    out.append("   l != 0 bracket of C40 (CODATA22 lines 1784-1794, hand reading) = %s; minus A_1^(6) of CODATA22"
               % lne0.str(13))
    out.append("     line 2962 (three-loop electron g-2, -1.181241456587): overlap %s. So it is the anomalous-moment term." % lne0_ok)
    if lines_c40_lne0 is not None:
        d_lne0 = sp.expand(lines_c40_lne0 - C40_LNE0_CODATA22_HAND)
        out.append("     mechanical reading of the same lines minus the hand reading: %s" % d_lne0)
        lne0_ok = lne0_ok and d_lne0 == 0
    ll = sp.Symbol("l", positive=True, integer=True)
    hyd_avg = sp.simplify((2 * ll + 2) / (-(ll + 1)) + (2 * ll) / ll)   # j = l + 1/2: kappa = -(l+1); j = l - 1/2: kappa = l
    he_avg = sum((2 * J + 1) * R(J * (J + 1) - 2 - 2, 2) for J in (0, 1, 2))
    out.append("   l != 0 part of C40 averaged over a fine-structure centroid: hydrogen sum_j (2j+1)/kappa = %s;"
               % hyd_avg)
    # spin-spin (rank-2 tensor) term of the anomalous moment: <(L S) J | [L2 x S2]^0 | (L S) J> is proportional
    # to (-1)^(L+S+J) {L S J; S L 2}; its (2J+1)-weighted sum over J vanishes.
    from sympy.physics.wigner import wigner_6j
    he_tensor = sum((2 * J + 1) * (-1)**(1 + 1 + J) * wigner_6j(1, 1, J, 1, 1, 2) for J in (0, 1, 2))
    out.append("     helium 2^3P sum_J (2J+1) <L.S>_J = %s; rank-2 (spin-spin) term, sum_J (2J+1) (-1)^(L+S+J)"
               " {L S J; S L 2} = %s." % (he_avg, sp.nsimplify(he_tensor)))
    out.append("     So for a centroid the contact part alone remains.")
    results["C40"] = bool(c40_same) if c40_same is not None else None
    results["centroid"] = hyd_avg == 0 and he_avg == 0 and sp.nsimplify(he_tensor) == 0 and lne0_ok
    results["C40"] = results["C40"] and egs_dec_ok if results["C40"] is not None else None
    results["MvR00_decimal_differs"] = mvr_differs
    # Anchor for the rule "Q1 -> half the one-electron contact density" that does not rest on my algebra:
    # PYP21 line 389 writes E_VP's contact terms as (1/pi)(... - pi^2/54 Z^2 - (1/15) Z^2 ln alpha^-2) Z Q1.
    # A hydrogenic coefficient c (in alpha (Z alpha)^6/(pi n^3) m) becomes (c/2) Z^3 Q1/pi under the same rule.
    La_ = sp.Symbol("La")
    vp389 = (1 / pi) * (R(137, 1050) * Zs**2 - pi**2 / 54 * Zs**2 - R(1, 15) * Zs**2 * La_) * Zs * sp.Symbol("Q1")
    per_q1 = sp.expand(vp389 / (Zs**3 * sp.Symbol("Q1") / pi))
    wk_pi2 = per_q1.coeff(pi, 2)            # coefficient of pi^2: should be (-1/27)/2
    lg = per_q1.coeff(La_)                  # coefficient of ln alpha^-2: should be V61/2
    anchor = wk_pi2 == R(-1, 27) / 2 and lg == V61_CODATA22 / 2
    out.append("   Anchor (PYP21 line 389, E_VP): per Z^3 Q1/pi, the pi^2 term %s = half of Wichmann-Kroll's -pi^2/27"
               % (wk_pi2 * pi**2))
    out.append("     and the ln alpha^-2 term %s = half of V61 = -2/15: %s. The same rule as used for E_rad2, E_rad3."
               % (lg, anchor))
    results["normalization"] = n2 and n3 and anchor
    out.append("   Verdict C40: %s" % ({True: "MATCH (exact)", False: "DIFFERENCE", None: "not checked"}[results["C40"]]))
    out.append("")

    # ---------------------------------------------------------------- 3, 4. A6i and beta
    out.append("3-4. He+ E_SE + E_L (PYP21 lines 679-684) against A62, A61, A60, and beta against L(1S)")
    total = sp.expand((HEP_SE + HEP_L) * pi / Zs**6)
    lam_free = sp.expand(sp.diff(total, lnLam)) == 0
    out.append("   Sum independent of Lambda: %s" % lam_free)
    tL = sp.expand(total.subs(lnZa, -Lsym / 2).subs(lnLam, 0))   # ln(Z alpha) = -L/2; Lambda checked above
    poly = sp.Poly(tL, Lsym)
    A62_p = sp.nsimplify(poly.coeff_monomial(Lsym**2))
    A61_p = sp.simplify(poly.coeff_monomial(Lsym))
    A60_p = sp.expand(poly.coeff_monomial(1))
    out.append("   From PYP21: A62 = %s, A61 = %s, A60 = %s" % (A62_p, A61_p, A60_p))
    a62_ok = A62_p == A62_CODATA22 == A62_YPP19
    a61_cod = sp.simplify(sp.expand_func(A61_CODATA22.subs(n, 1)))
    a61_ypp = sp.simplify(sp.expand_func(A61_YPP19.subs(n, 1)))
    a61_ok = sp.simplify(A61_p - a61_cod) == 0 and sp.simplify(A61_p - a61_ypp) == 0
    a61_val = to_arb(A61_p)
    out.append("   A62: CODATA22 line 1425 and YPP19 line 312 give -1: %s" % a62_ok)
    out.append("   A61(1S): CODATA22 lines 1427-1430 at n = 1 give %s; YPP19 lines 314-315 give %s; equal to PYP21's: %s"
               % (a61_cod, a61_ypp, a61_ok))
    out.append("     value %s; YPP19 line 316 prints 5.419373685: %s" % (fmt(a61_val, 12), rounds_to(a61_val, A61_YPP19_1S_PRINTED)))
    cH = to_arb(A60_p.subs(beta, 0))
    out.append("   Constant of E_SE(He+) (PYP21 line 680-681): %s; JCP05 line 1244 prints H(1S) = -3.66423998: %s"
               % (fmt(cH, 12), rounds_to(cH, JCP05_HCAL)))
    # beta: JCP05 Table I gives L(1S) = beta_1 + beta_2 + beta_3 = -27.25990948(1).
    bsum = sum((ball(*b) for b in JCP05_BETA), arb(0))
    out.append("   JCP05 line 1244: beta_1 + beta_2 + beta_3 = %s; printed L(1S) = -27.25990948(1); consistent: %s"
               % (bsum.str(10), overlaps(bsum, ball(*JCP05_LCAL))))
    mag = BETA_PYP21 == JCP05_LCAL[0].lstrip("-")
    out.append("   |beta| as printed in PYP21 (27.25990948) equals |L(1S)| of JCP05 to every printed digit: %s" % mag)
    a60_with = ball(*JCP05_LCAL) + cH
    a60_print = ball(BETA_PYP21) + cH
    out.append("   A60 = beta + H with beta = L(1S) = -27.25990948(1): %s" % a60_with.str(10))
    ok60 = []
    for name, ref in (("JCP05 line 1244", A60_JCP05), ("YPP19 line 338", A60_YPP19), ("EGS01 line 3206", A60_EGS01)):
        o = overlaps(a60_with, ball(*ref))
        ok60.append(o)
        out.append("     vs %s, %s(%s): overlap %s" % (name, ref[0], ref[1][-1], o))
    out.append("   A60 with beta = +27.25990948 as printed in PYP21: %s; overlaps -30.92414946: %s"
               % (a60_print.str(10), overlaps(a60_print, ball(*A60_JCP05))))
    results["A6i"] = a62_ok and a61_ok and all(ok60) and lam_free \
        and rounds_to(a61_val, A61_YPP19_1S_PRINTED) and rounds_to(cH, JCP05_HCAL)
    results["beta"] = mag and overlaps(bsum, ball(*JCP05_LCAL)) and all(ok60) and not overlaps(a60_print, ball(*A60_JCP05))
    out.append("   Verdict A6i: %s" % ("MATCH" if results["A6i"] else "DIFFERENCE"))
    out.append("   Verdict beta: %s" % ("DIFFERENCE IN SIGN ONLY: beta = -27.25990948 (JCP05's L(1S)); "
                                       "PYP21's printed + sign is a typo (C0's M1)" if results["beta"] else "UNRESOLVED"))
    out.append("")

    # ---------------------------------------------------------------- 5. VP
    out.append("5. He+ E_VP: PYP21r line 2215 (Uehling, nS) + line 2224 (Wichmann-Kroll)")
    unit = Zs**6 / (pi * n**3)         # alpha (Z alpha)^6 / (pi n^3) m, in units alpha^7 m
    ue_with_pi = sp.expand(sp.expand_func(UE_PYP21R_PRINTED / pi / unit))
    ue_as_printed = sp.expand(sp.expand_func(UE_PYP21R_PRINTED / unit))
    wk = sp.simplify(WK_PYP21R / unit)
    v61 = sp.expand(ue_with_pi).coeff(Lsym)
    out.append("   With the 1/pi (C0's M2), in units alpha (Z alpha)^6/(pi n^3) m:")
    out.append("     coefficient of L: %s (CODATA22 V61 line 1501, YPP19 line 261, EGS01 line 3442: -2/15): %s"
               % (v61, v61 == V61_CODATA22 == V61_YPP19 == V61_EGS01))
    c1 = sp.simplify(sp.expand_func((ue_with_pi - v61 * Lsym).subs(n, 1)))
    c2 = sp.simplify(sp.expand_func((ue_with_pi - v61 * Lsym).subs(n, 2)))
    ok1 = sp.simplify(c1 - V60_1S_YPP19) == 0 and sp.simplify(ue_with_pi.subs(n, 1) - VP_1S_EGS01) == 0
    ok2 = sp.simplify(c2 - V60_2S_YPP19) == 0 and sp.simplify(sp.expand_func(ue_with_pi.subs(n, 2)) - VP_2S_EGS01) == 0
    out.append("     n = 1 constant: %s; YPP19 line 273 and EGS01 lines 3461-3463: %s" % (sp.nsimplify(c1), ok1))
    out.append("     n = 2 constant: %s; YPP19 line 274 and EGS01 lines 3466-3468: %s" % (c2, ok2))
    wk_ok = sp.simplify(wk - WK_CODATA22) == 0 and sp.simplify(wk - WK_YPP19) == 0 and sp.simplify(wk - WK_EGS01) == 0
    out.append("     Wichmann-Kroll: %s (CODATA22 lines 1506-1507, YPP19 line 276, EGS01 lines 3530-3531): %s"
               % (wk, wk_ok))
    v61_noπ = sp.expand(ue_as_printed).coeff(Lsym)
    out.append("   Without the 1/pi (line 2215 as printed) the L coefficient would be %s, not -2/15." % v61_noπ)
    results["VP"] = (v61 == V61_CODATA22) and ok1 and ok2 and wk_ok
    out.append("   Verdict VP: %s" % ("MATCH (with the 1/pi)" if results["VP"] else "DIFFERENCE"))
    out.append("")

    # ---------------------------------------------------------------- 6. Uehling low-momentum expansion (A2 row VP1)
    out.append("6. Uehling term at low momentum (A2 row VP1): PYP21r lines 2053-2073")
    v = sp.Symbol("v", positive=True)
    # omega(q^2) = (alpha/pi) sum_j q^(2j) I_j, I_j = int_4^oo u(t) t^(-j-1) dt (units m = 1); t = 4/(1 - v^2)
    tt = 4 / (1 - v**2)
    u_v = R(1, 3) * v * (1 + 2 / tt)                       # u(k^2) with sqrt(1 - 4/t) = v
    dt = sp.diff(tt, v)
    moments = [sp.simplify(sp.integrate(sp.simplify(u_v * tt**(-j - 1) * dt), (v, 0, 1))) for j in (1, 2, 3)]
    out.append("   Moments of PYP21r's spectral function u (line 2061): I1 = %s, I2 = %s, I3 = %s" % tuple(moments))
    exp_ok = moments[0] == R(1, 15) and moments[1] == R(1, 140)
    out.append("     so omega(q^2) = (alpha/pi)(q^2/15 + q^4/140 + ...), as printed at line 2066: %s" % exp_ok)
    # Static Coulomb photon: q0 = 0, so the argument is -qv^2; V(qv) = -4 pi Z alpha / qv^2 times [1 - omega].
    al, Zc, qv2 = sp.symbols("alpha Z_c qv2", positive=True)
    omega = al / pi * (moments[0] * (-qv2) + moments[1] * qv2**2)
    dV = sp.expand(-4 * pi * Zc * al / qv2 * (-omega))      # V (1 - omega) - V
    c0, c2 = dV.coeff(qv2, 0), dV.coeff(qv2, 1)             # qv^0 -> delta^3(r), qv^2 -> -grad^2 delta^3(r)
    dv1_ok = sp.simplify(c0 - (-R(4, 15) * al**2 * Zc)) == 0
    dv2_ok = sp.simplify(-c2 - (-al**2 * Zc / 35)) == 0
    out.append("   Coordinate space: delta V = %s delta^3(r) + %s grad^2 delta^3(r)" % (c0, -c2))
    out.append("     = PYP21r's delta V^(1) (line 2072): %s; delta V^(2) (line 2073): %s" % (dv1_ok, dv2_ok))
    egs_ok = sp.simplify(c0 - (-R(4, 15) * al * (Zc * al))) == 0
    out.append("     delta V^(1) = EGS01's -(4/15) alpha (Z alpha)/m^2 delta(r) (lines 981-982): %s" % egs_ok)
    out.append("     (the q^4 coefficient 1/140 rests on PYP21r's own spectral function, line 2061, the standard")
    out.append("      one-loop form; no second printed source for it among those read here)")
    results["VP1"] = exp_ok and dv1_ok and dv2_ok and egs_ok
    out.append("")

    # ---------------------------------------------------------------- second reading of PYP21's He+ lines
    out.append("7. Consistency with C0's hand transcription of the same He+ lines (helium/checks/c0/formulas.py).")
    out.append("   Not an independent reading: I had read C0's file before writing mine. C0 checked its file")
    out.append("   mechanically against the LaTeX; the physics cross-checks above are the independent tests.")
    c0_path = pathlib.Path(__file__).resolve().parents[1] / "c0" / "formulas.py"
    try:
        # C0's formulas.py (helium/checks/c0), itself checked mechanically there; loaded by path
        import importlib.util
        spec = importlib.util.spec_from_file_location("c0_formulas", c0_path)
        c0f = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(c0f)
        d_se = sp.expand(HEP_SE - c0f.HEP_SE)
        d_l = sp.expand(HEP_L - c0f.HEP_L)
        d_vp = sp.simplify(sp.expand_func((UE_PYP21R_PRINTED / pi + WK_PYP21R).subs({n: 1, Lsym: -2 * lnZa}) - c0f.HEP_VP))
        second = d_se == 0 and d_l == 0 and d_vp == 0
        out.append("   E_SE(He+): difference %s; E_L(He+): difference %s; E_VP(He+) at n = 1 with 1/pi: difference %s"
                   % (d_se, d_l, d_vp))
    except (ImportError, FileNotFoundError):
        second = None
        out.append("   C0's formulas.py not found; skipped")
    results["second_reading"] = second
    out.append("")

    status = {
        "B50": "match" if results["B50"] else "DIFFERENCE",
        "C40": {True: "match (exact)", False: "DIFFERENCE", None: "not checked (no sources)"}[results["C40"]],
        "MvR00_decimal": ("documented difference: MvR00 prints 0.417508, its formula gives 0.4175038"
                          if results["MvR00_decimal_differs"] else "agrees"),
        "normalization": "match" if results["normalization"] else "DIFFERENCE",
        "centroid": ("l != 0 part of C40 = -A_1^(6); its spin-orbit and spin-spin parts average to zero"
                     if results["centroid"] else "DOES NOT AVERAGE OUT"),
        "A6i": "match" if results["A6i"] else "DIFFERENCE",
        "beta": ("match in magnitude; PYP21's printed sign is a typo (beta = -27.25990948)"
                 if results["beta"] else "UNRESOLVED"),
        "VP": "match, with the 1/pi missing from PYP21r line 2215" if results["VP"] else "DIFFERENCE",
        "VP1": "match (q^2 and q^4 terms; leading term also EGS01)" if results["VP1"] else "DIFFERENCE",
        "second_reading": {True: "agrees with C0 (not independent)", False: "DIFFERS",
                           None: "skipped"}[results["second_reading"]],
    }
    out.append("Summary:")
    for k, v in status.items():
        out.append("  %-15s %s" % (k, v))
    text = "\n".join(out)
    print(text)
    return results


if __name__ == "__main__":
    main(sys.argv)
