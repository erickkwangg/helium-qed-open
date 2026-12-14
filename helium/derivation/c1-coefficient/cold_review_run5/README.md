# Run 5 cold review (helper agent): fine-structure log terms of 2³P_J

A helper agent of the lead's run 5 (2026-12-14, same model, separate context) wrote these scripts. It was given the operators and conventions of NOTES section 4e, but not our numbers. It did not read this directory or `JOURNAL.md`, `CLAIMS.md` or `helium/TASKS.md`. This is **not** a blind `checker` task, so claim P-033 stays `derived`. The scripts are copied unchanged from its scratch directory (`/tmp/coldrev5`). The lead has not reviewed them line by line.

What the agent computed:
- **[xabc.py](xabc.py)**: exact A₀, B₀, C₀ for J = 0, 1, 2 (SymPy).
  - It differentiates the full Cartesian 1s2p wave function and builds 9 × 9 (M_L × M_S) matrices with Clebsch–Gordan projection.
  - A separate hand-style reduction near coalescence gives the same values.
- **dS/dλ (our κ₁)**, by a different method from ours.
  - It uses no pair-function basis. It uses closed-form one-electron Dalgarno–Lewis functions α and β. Because H₀ is separable, the two pair-function terms sum to ⟨Vφ₀|α⊗β⟩.
  - [s4_tsub.py](s4_tsub.py) and [s4_tsub_hp.py](s4_tsub_hp.py) (argument: decimal digits) compute it semi-analytically at 40, 90 and 140 digits.
  - [s4_nested.py](s4_nested.py) is a second route: nested quadrature at 12 digits. Its output is [s4_nested.out](s4_nested.out).
  - [pslq_verify.py](pslq_verify.py) tests a closed form that PSLQ identified. This is an identification, not a derivation. The script still points at the old path `/tmp/coldrev5/s4_tsub_hp.py`; change it to rerun.
- **Checks of the method**:
  - [toy_check.py](toy_check.py) and [toy_check_h.py](toy_check_h.py): random-matrix models of the third-order formula.
  - [ode_check.py](ode_check.py) and [spectral_check.py](spectral_check.py): the DL functions.
  - [s4.py](s4.py): a slow 30-digit set-up. Its run was stopped before it finished.

All of the agent's numbers are estimates or exact as stated in its report. The comparison with ours is done in code by [compare_with_lead.py](compare_with_lead.py), with output in [compare_with_lead_output.txt](compare_with_lead_output.txt):
- **A, B, C:** identical for every J.
- **κ₁:** ours minus the review is +1.45 × 10⁻⁸, which is 0.04 of our stated u = 3.3 × 10⁻⁷.
- **T4a:** ours (closed form) equals the review's ⟨χ_A|V − E₁|χ_X⟩ to 4 × 10⁻¹⁸.
- **Effect on c₁(J):** using the review's κ₁ instead of ours would move c₁(J) by at most 8 × 10⁻⁸, which is negligible against the c₁ uncertainties of about 10⁻⁶.
