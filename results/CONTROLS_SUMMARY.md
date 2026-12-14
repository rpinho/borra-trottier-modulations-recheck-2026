# Controls summary (written 2026-12-14, BEFORE the primary statistic was computed)

## C1 injection (500 real LAMOST control spectra, W = 1 + A cos(2 pi nu t0 + phi))
| A | detected (SNR > 5.5) | median SNR |
|---|---|---|
| 0 | 0.000 | 1.98 |
| 0.3% | 0.052 | 2.87 |
| 0.5% | 0.288 | 4.30 |
| 1% | 0.754 | 8.24 |
| 2% | 0.924 | 16.3 |
| 3% | 0.980 | 24.5 |
| 5% | 0.996 | 39.9 |
A50 (log-linear interpolation between 0.5% and 1%) = 0.69% of the continuum. The power check injects A = 0.69%
into the BT16 stars' own LAMOST spectra (controls untouched).

## C3 noise null (3,245 control spectra replaced by Gaussian noise with their own ivar)
0 of 3,245 above 5.5 (expected ~0.003 for ~3 window bins x 2.7e-7). Above 4: 4 of 3,245 (0.12%; Rayleigh expectation
for 2–3 bins ~0.07–0.1%, ~2–3 spectra). Max 4.59. PASS.

## C2 reproduction on SDSS DR17
- BT16 stars' own SDSS spectra: 227 of 228 analysed (1 has no good pixels). Our window SNR: median 3.90 (IQR 3.20–4.32,
  max 5.40); 8 of 228 (3.5%) above 5.0, none above 5.5. BT16's own quoted SNR for the same stars: median 5.19 (5.00–6.09).
  Spearman rho (ours vs BT16's) = 0.18 (p = 0.008).
- SDSS spectra of LAMOST controls (position-checked): 120 of 124 analysed; median 2.49 (IQR 1.75–3.00, max 4.50); 0 above 5.0.
- BT16 stars vs SDSS controls: Mann-Whitney one-sided p = 9e-29.
- Frozen pass criterion (> 50% of BT16 stars above 5.0 AND above controls): **FAILS on the first part** (3.5% above 5.0).
  Our implementation does find the BT16 stars strongly elevated at the window in SDSS, on an SNR scale about 0.75x
  BT16's (likely the noise estimator: BT16's 250-sample boxes vs our A1 local box excluding the window). Per FREEZE,
  the LAMOST result is therefore reported as conditional on this partial reproduction.

## Correction after referee round 1 (2026-12-14, after the primary statistic)
The sentence above attributing the SNR-scale gap to the noise estimator is wrong. BT16's estimator (sigma^2 = sum I^2/500
over the fixed 250-bin box holding the window, peak included) gives a median of 3.30 on the same 227 SDSS spectra,
lower than ours (3.90), with r = 0.985 to our SNR; 0 of 227 exceed 5.0. The gap is unexplained. Candidates: regression
to the mean (BT16 listed the extreme tail of ~2.5 million spectra) and the DR8 -> DR17 reduction change.
Also: the BT16-vs-SDSS-control excess is on the spectra the stars were selected from, so it is expected from selection
alone and is not evidence that the pipeline is sensitive to a BT16 signal.

Round 3: cause unknown and untested; the leading candidate is regression of the tail selected on BT16's statistic onto
ours (a correlated but different quantity on the same spectra). See RESULT.md "What the null is a null of" and results/variant_lit_summary.json.
