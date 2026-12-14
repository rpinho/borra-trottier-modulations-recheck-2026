# FREEZE: Borra & Trottier (2016) spectral modulations in LAMOST DR10

Frozen 2026-12-13, before any LAMOST or SDSS spectrum of a Borra & Trottier (BT16) star or of a control star was opened.
Inputs read before freezing: the BT16 paper and its Tables 1–2 (228 listed stars), Borra 2012/2013, Isaacson et al.
2019, Hippke 2019 (`_work/PRIOR_ART_NOTES.md`), and the data layouts of three unrelated LAMOST and one unrelated SDSS
spectrum (`_work/DATA_ACCESS_NOTES.md`). Any later change is an amendment, recorded with its reason in
`AMENDMENTS.md`.

## Question
BT16 found a Fourier peak at a delay t ≈ 1.6465e-12 s (window 1.6453–1.6474e-12 s) in 228 listed SDSS spectra of
mostly F2–K1 stars, about 1% of such stars, and proposed it as a possible ETI signal. Isaacson et al. 2019 saw nothing in
three of them at R = 95,000. Hippke 2019 argued that peaks at such delays come from the spacing of ordinary absorption
lines. Here: in LAMOST DR10 low-resolution spectra, an independent telescope, spectrograph and pipeline, do the BT16
stars show the peak more strongly than matched stars that BT16 did not list?

- H0: BT16 stars and matched controls have the same distribution of window SNR in LAMOST (the BT16 selection does not
  carry over to an independent instrument).
- H1: BT16 stars have higher window SNR than their matched controls in LAMOST.

## Pipeline (`scripts/bt_fft.py`, one implementation; a second, independent implementation is written blind from this
recipe and must agree, see "Swarm")
For each spectrum (LAMOST COADD or SDSS COADD table):
1. Use pixels with ivar > 0 and no ANDMASK/and_mask bit set; linearly interpolate across rejected pixels (BT16 describes
   no masking; this is the minimal choice and is applied identically to every star).
2. Wavelength in vacuum Å. ν = c/λ. Flux per unit frequency: F_ν ∝ F_λ λ² (B13).
3. Interpolate linearly onto M = 3900 equally spaced frequencies spanning the spectrum's own [ν_min, ν_max].
4. Subtract a centred moving average whose length is 2.5% of M (97 samples, B13); trim the first and last 49 samples.
5. FFT modulus I_k of the remaining samples (no apodization, as BT16). Delay of bin k: t_k = k / Δν_span, where Δν_span is
   the frequency span of the trimmed series.
6. Noise: σ² = mean(I_k²)/2 over bins with t_k in [t(N=250), t_max], excluding bins within ±0.03e-12 s of the BT window
   (the Rayleigh scale; BT16 used 8 boxes of 250 samples with σ² = ΣI²/500, which is the same estimator per box).
7. Window SNR = max I_k/σ over bins with t_k in [1.6453e-12, 1.6474e-12] s, widened to include the nearest bin on each
   side when no bin centre falls inside (LAMOST and SDSS spans give ~2 bins).
Detection: window SNR > 5.5 (BT16's DR8 threshold).

## Data
- BT16 stars: the 228 listed in BT16 Tables 1–2 (`data/raw/prior_art/pasp_128_114201_tables1_2_combined.csv`).
  The 6 stars of the abstract's 234 that are not listed cannot be tested.
- LAMOST DR10 v2.0 LRS: each BT16 star matched within 3″ by the LAMOST query service; all its LRS spectra are used; the
  primary statistic uses the spectrum with the highest S/N in g. Stars with no LAMOST spectrum, or best S/N(g) < 10, are
  reported and dropped.
- Matched controls: for each matched BT16 star, the K = 50 nearest LAMOST DR10 stars (not in BT16) in standardized
  distance over Teff (σ 100 K), log g (0.2), [Fe/H] (0.2) and log10 S/N(g) (0.1), required to lie within Teff ± 300 K,
  log g ± 0.5, [Fe/H] ± 0.5 and S/N(g) ratio 0.67–1.5, using LASP parameters. If fewer than 20 qualify, the star is
  reported and dropped.
- SDSS DR17 spectra of the BT16 stars (plate/mjd/fiber from BT16), for the reproduction control.

## Primary statistic and decision (one test)
For each matched BT16 star, r = fraction of its controls with window SNR below the star's (ties count half). Under H0,
r ~ Uniform(0,1). Test: one-sided test that mean(r) > 0.5, with the p-value from 100,000 permutations that swap the BT16
star with a random one of its controls. Pre-registered threshold: p < 0.001 → "BT16 stars show excess window power in
LAMOST" (replication of the selection, not of an ETI interpretation). Otherwise → "no excess detected", reported with
the injection-calibrated sensitivity (below).
Secondary, reported regardless: detection fractions (SNR > 5.5) for BT16 stars vs controls with Fisher's exact test;
the same test using every LAMOST spectrum per star; the same test on the red half (λ > 5950 Å) and blue half
(λ < 5700 Å) separately.

## Controls (all run before the primary statistic is computed)
- C1 Injection: multiply real control spectra by W = 1 + A cos(2π ν t0 + φ), t0 = 1.6465e-12 s, random φ, for A in
  {0.3, 0.5, 1, 2, 3, 5}% of the continuum, and run the full pipeline. Report detection fraction vs A and A50. Also
  inject at A50 into the BT16 stars' own LAMOST spectra and confirm the primary test then reaches p < 0.001
  (power check).
- C2 Reproduction on SDSS: run the same pipeline on the SDSS DR17 spectra of the BT16 stars and on SDSS spectra of their
  LAMOST controls that have SDSS spectra (via the LAMOST–SDSS DR14 cross-match). Pass = most BT16 stars (> 50%) give
  window SNR > 5.0 on SDSS and their SNR exceeds the SDSS controls'. If this fails, our reimplementation does not
  reproduce BT16, and the LAMOST result is reported as conditional on that.
- C3 Noise null: replace each control spectrum by Gaussian noise with its own ivar (no stellar lines); the window
  false-positive rate must match the Rayleigh expectation (per bin exp(−5.5²/2) ≈ 2.7e-7) within Poisson error.
- C4 Resampled-grid test: re-run the BT16 stars and their controls after re-sampling each spectrum onto a log-λ grid
  offset by half a pixel with a 1.3e-4 dex step before step 2. A real modulation of the star's light keeps its rank;
  a sampling artefact changes it. Report the primary statistic on both grids.
- C5 Population: a random sample of 20,000 LAMOST DR10 F2–K1 dwarfs (log g > 4.0, S/N(g) > 30) plus 2,000 A-type and
  2,000 K5–K7 dwarfs: window detection rate and mean window SNR vs spectral type, compared with the same statistic at 20
  off-window delays of the same t range. Tests whether the window is special in LAMOST at all, and whether BT16's
  spectral-type pattern (excess in F2–K1, deficits at A and K5–K7) appears.

## Swarm
- Two independent implementations of the pipeline (mine and one written blind from this file by a separate agent);
  they must agree on window SNR to within 5% median relative difference on 200 test spectra before any target result
  counts. Disagreements are investigated and recorded.

## What this test cannot do
It cannot say what causes a peak. A replication would mean that the BT16 stars differ from similar stars in an
independent instrument; it would not by itself mean ETI. A null would mean that the BT16 selection does not carry over
to LAMOST at the sensitivity measured in C1; it would not rule out signals below that level or in the 6 unlisted stars.
