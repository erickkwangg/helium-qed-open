# Run 6 cold review (helper agent): S_R3 at leading order

A helper agent of the lead's run 6 (2026-12-14, same model, separate context) wrote these scripts. It was given the definition of S_R3,₀ (the operator h_R⁰ at leading order, the reduced resolvent, the states and normalization), but not our code or our numbers. It was told not to read this directory or `JOURNAL.md`, `CLAIMS.md` or `helium/TASKS.md`. This is **not** a blind `checker` task, so claim P-034 stays `derived`. The scripts are copied unchanged from its scratch directory (`/tmp/cold_review_run6`); generated caches (`__pycache__`, `*.pkl`) are not copied. The lead has not reviewed them line by line.

The agent reports that it read nothing in the repository. Total compute was about 9 minutes. Its scripts still point at `/tmp/cold_review_run6` (in `sys.path`, and for the cache `dl_functions.pkl` that `dl_functions.py` writes and `common.py` reads); change that path to rerun them.

What the agent computed (Z-scaled units, leading order):
- **Its own Dalgarno–Lewis functions** ([dl_functions.py](dl_functions.py), SymPy; shared definitions in [common.py](common.py)).
  - On a product of orbitals, h_R⁰ reduces to a one-body operator O = −½(ε + 1/r)² − ¼ r⁻² ∂_r per electron.
  - χ = (1 − P₁₂)/√2 [g_1s(1) φ_b(2) + φ_1s(1) g_b(2)], where each g solves (ε − h) g = (O − ⟨O⟩) φ with ⟨φ|g⟩ = 0. It found every g in closed form, with ln r terms.
- **Exact checks** ([two_electron_check.py](two_electron_check.py)): every radial equation has residual 0 and every overlap ⟨φ|g⟩ is 0. ⟨O⟩ equals the hydrogenic p⁴ + Darwin energies (−1/8, −5/128, −7/384). The full equation (E₀ − H₀)χ = (h_R⁰ − ⟨h_R⁰⟩)ψ₀ has residual 0. A deliberately corrupted input fails the check.
- **Main route** ([integrals.py](integrals.py)): the angular integral of 1/r₁₂³ exactly (averaged over M for 2³P); then r₁ = tρ, r₂ = ρ, the ρ integral analytically and the t integral in mpmath (tanh-sinh and Gauss–Legendre). ⟨1/r₁₂⟩ through the same pipeline reproduces 137/729 and 1481/6561 to 40 digits; the norm is 1 and ⟨ψ₀|χ⟩ = 0.
- **Second route** ([crosscheck_quad.py](crosscheck_quad.py)): explicit 3D orbitals, an average over p_x, p_y, p_z, and a (r₁, r₂, r₁₂) quadrature in double precision without its angular kernels, at two resolutions. It agrees with the main route to about 10⁻¹⁶.
- **⟨1/r₁₂³⟩ exactly** ([exact_r12m3.py](exact_r12m3.py), SymPy): −3926/405 + (376/27) ln 2 + (4/81) ln 3 for 2³S and −1654/1215 + (160/81) ln 2 + (4/243) ln 3 for 2³P.
- **High precision and PSLQ** ([highprec.py](highprec.py), argument: decimal digits): S_R3,₀ at 40, 60 and 120 digits. The 40- and 120-digit runs differ by 3 × 10⁻²⁸ (2³S) and 5 × 10⁻²⁷ (2³P), so its error estimate is below 10⁻²⁶.
  - S_R3,₀(2³S) = 0.008 606 015 625 345 823 693 840 422 28…
  - S_R3,₀(2³P) = 0.011 279 139 913 827 356 177 278 375 20…
  - PSLQ at 120 digits found closed forms that match to 10⁻¹²¹. This is an identification, not a derivation:
    - 2³S: 7π²/6 − 47617/4050 + (6539/2430) ln 2 + (101/1620) ln 3 − (281/81) ln²2 − (8/81) ln 2 ln 3 + (4/81) ln²3
    - 2³P: 304π²/2187 − 12151/14580 − (10879/21870) ln 2 + (233/4374) ln 3 − (119/243) ln²2 − (20/729) ln 2 ln 3 + (19/1458) ln²3 − Li₂(1/3)/729

What the agent flagged:
- **A sign slip in the lead's hint.** The lead's prompt said ∇²φ = 2(ε + 1/r)φ. The correct relation is ∇²φ = −2(ε + 1/r)φ. The agent used the correct sign. The slip would cancel anyway, because the factor enters twice in ∇₁²∇₂². Our code does not depend on that hint: run 4's [s_hr_dl.py](../s_hr_dl.py) states the reduction with the correct relation (its docstring), its O is the same as the agent's, and its S_HR,₀ reproduces YPP23's analytic c₀⁽⁷,¹⁾ within the printed rounding (NOTES section 4d).
- It read (r·∇)/r³ as r⁻² ∂_r acting on ψ₀. That reproduces the Darwin term: ⟨h_R⁰⟩ = −21/128 for 2³S and −55/384 for 2³P.
- χ is singular at the nucleus. Its s parts go like ln r, and its 2p part tends to a constant times Y₁M, which depends on direction. Basis sets built on r^l behaviour will converge slowly for χ.
- For 2³P it averaged over M; the result does not depend on M.

Comparison with ours (all numbers here are estimates, except the exact ⟨1/r₁₂³⟩):
- **S_R3,₀:** our 30-digit values ([s_r3_lo_mp_output.txt](../s_r3_lo_mp_output.txt)) minus the review's are −5.0 × 10⁻²³ (2³S) and −1.3 × 10⁻²² (2³P), inside our own error estimates there (1.5 × 10⁻²¹ and 3.6 × 10⁻²¹). Our double-precision values, which the assembly uses, differ by 4 × 10⁻¹⁵ and 3 × 10⁻¹⁵, well inside u = 10⁻¹³.
- **⟨1/r₁₂³⟩:** run 5's Q₉ minus the exact value is 8 × 10⁻¹⁷ (2³S) and 3 × 10⁻¹⁶ (2³P). Our 30-digit values are 4 × 10⁻²⁴ and 3 × 10⁻²⁴ high. That matches the norm deficit of our quadrature, whose radial panels stop at r = 64.

The comparison with our values is done in code by [compare_with_lead.py](compare_with_lead.py), with output in [compare_with_lead_output.txt](compare_with_lead_output.txt).
