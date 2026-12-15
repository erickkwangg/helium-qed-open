# LU16 as read by the project owner (2026-12-15)

Source: P.-L. Luo, J.-L. Peng, J. Hu, Y. Feng, L.-B. Wang and J.-T. Shy, "Precision frequency measurements of ³,⁴He 2³P → 3³D transitions at 588 nm", Phys. Rev. A 94, 062507 (2016), doi:10.1103/PhysRevA.94.062507. Published version, 5 pages, obtained by the owner; SHA-256 of the PDF begins 990ca7870a1a88d5. The PDF is copyrighted and is not in this repository. Facts below were read from it (text extraction, checked against a rendered image of page 3) and are the only content of the paper used. A blind re-read by an agent is not possible (the paper is not open), so treat these as a single transcription.

## Laboratory and method

- National Tsing Hua University and ITRI, Hsinchu, Taiwan, with SIOM Shanghai. Not the Hefei group of the 2017/2024 2³S–2³P measurements.
- Doppler-free **intermodulated fluorescence** spectroscopy (their ref. [17]), one photon at 588 nm. Two beams from a 50:50 splitter, chopped at 559 and 399 Hz, detected at the sum frequency 958 Hz, in a 15-cm sealed Pyrex cell with an rf discharge. Fluorescence detected through a 586 nm filter (20 nm band).
- Frequency from an Er-fiber comb referenced to a Cs clock; laser at 1176 nm, doubled.
- Spectra fitted with a single Lorentzian; residuals described as symmetric; scans in both directions show no difference.

## Extrapolations (page 3, Fig. 4 and text)

- Cells of pure ⁴He at 100, 150 and 200 mTorr (5% pressure uncertainty each). rf power varied 5–22 W with no significant change of centre or width.
- For each pressure, centre and width extrapolated to zero light power; then a **linear extrapolation to zero pressure**.
- Pressure shift **633(173) kHz/Torr**; pressure broadening 48.2(4.8) MHz/Torr. (Text extraction garbles the shift's digits; the rendered page reads 633(173) in both the caption and the text.)
- Width at zero power and pressure: 18.5(8) MHz, against a natural width of 11.2 MHz.
- Example conditions (Fig. 3): 200 mTorr, total laser power 11 mW, discharge 22 W.

## Table I, correction and uncertainty budget for ⁴He 2³P₀ → 3³D₁ (kHz)

| Source | Shift | Uncertainty |
|---|---|---|
| Statistical error | 0 | 26 |
| OFC accuracy | 0 | 2 |
| Frequency locking of ECDL and OFC | 0 | 2 |
| Second-order Doppler shift | 4 | 1 |
| Zeeman effect | 0 | <1 |
| Overall | 4 | 28 |

- Result: 510 059 755.352(28) MHz.
- **No recoil entry.** The word "recoil" does not occur anywhere in the paper (whitespace-insensitive search of the extracted text). No pressure-extrapolation entry either; it appears to sit inside the 26 kHz "statistical" line (*owner's reading*).
- They derive E_I(2³S₁) = 1 152 842 743.029(34) MHz using 3³D₁ theory [their ref. 1] and an older 2³S₁–2³P₀ value [their ref. 6].

## What this settles, and what it does not

- Settled: LU16 applied no correction for the photon recoil (δ = hν²/(2Mc²) = 144.3 kHz at 588 nm, RV3 section 2.4).
- Not settled: how large the recoil shift of an intermodulated-fluorescence line centre actually is under these conditions. Saturation signals carry a recoil doublet at ν₀ ± δ whose weights depend on the level lifetimes, branching, collisions and the detection scheme; RV3's crude rate model gives 0.25δ–1.45δ. Task RV4 computes it.
