# Amendments to FREEZE.md

## A1 (2026-12-13, before any BT16 or control spectrum was opened): local noise box
Found while testing the pipeline on pure white noise and on three unrelated LAMOST spectra (data/raw/access_test).
The interpolation onto an equal-frequency grid colours the noise: mean I² falls from 1.28 to 0.77 (relative) across
delays N = 250 to 1900, so a single σ over all delays (FREEZE step 6) mis-scales the SNR (white-noise KS test against a
Rayleigh: p = 3e-22). BT16 computed σ in local boxes of 250 samples. New step 6: σ² = mean(I_k²)/2 over the 250 bins
centred on the window (±125 bins around the first window bin), excluding bins within ±0.03e-12 s of the window. With
this, white noise gives a Rayleigh distribution (KS p = 0.10) and the expected exceedance rate (3.4e-4 above 4 vs 3.4e-4).
Nothing else changes. Both implementations use the amended step 6.

## A2 (2026-12-13, before any BT16 or control spectrum was opened): window robust to bin placement
Found in the implementation cross-check on 200 population spectra (not target data). The frozen window
[1.6453, 1.6474]e-12 s is about one bin wide, so which bin it contains depends on each spectrum's frequency span;
implementation B used a span of (n−1)·δν instead of n·δν (a 0.05% delay-scale difference, ~0.4 bin), and in ~5% of
spectra the two picked different bins (SNR differing by up to 110%) although the median difference was 1%. A real
modulation would also split its power between neighbouring bins. Changes: (1) delays are the standard DFT ones,
t_k = k / (n·δν) with n the number of samples after trimming and δν the grid spacing; (2) the window is every bin with
t_k in [1.6453e-12 − Δt/2, 1.6474e-12 + Δt/2], Δt = 1/(n·δν) (normally 2–3 bins); window SNR = max I/σ over those bins.
The noise box (A1) is unchanged except that it now excludes these window bins as well.

## A3 (2026-12-14, before the C5 population spectra or the off-window statistic of any star were computed): C5 delays
FREEZE C5 says "20 off-window delays of the same t range" without listing them. Fixed now: windows of the same width as
the BT16 window, centred at f x 1.64635e-12 s with f = linspace(0.60, 1.40, 22) minus the two values nearest 1
(0.981, 1.019), each scored with the A1 local box and A2 bin rule (`scripts/c5_population.py`). Reported: window vs
off-window detection rate and mean SNR, overall and by LASP subclass group (A, F2–K1, K5–K7). The same script is also
run, as a secondary look-elsewhere check, on the BT16 LAMOST spectra and their controls: is any BT16 excess specific to
the window, or present at every delay?
Also fixed now (FREEZE "the same test using every LAMOST spectrum per star"): every LAMOST spectrum with S/N(g) >= 10 of
a BT16 star is ranked against that star's controls, the star's r is the mean over its spectra, and the same
permutation test is run with the star's mean (implemented as `primary.py --all-spectra`).

## A4 (2026-12-14, after the LAMOST outcome, before any DESI spectrum was opened): DESI DR1 as a third instrument
Exploratory addition (FREEZE asked for "any other public spectra"). A crossmatch (2″) finds DESI DR1 spectra for 27 BT16
stars (`data/raw/other_surveys/desi_dr1_iron_healpix_redrock_xmatch2arcsec.csv`). Frozen now:
- Spectra: DESI-DR1 via the NOIRLab SPARCL service (combined brz coadd, vacuum λ, flux/ivar/mask), the specprimary
  spectrum of each target; `mask != 0` treated as bad. Pipeline unchanged (`bt_fft.py`, A1/A2 window and noise).
- Controls: for each BT16 star, DESI-DR1 specprimary spectra with spectype STAR, the same redrock subtype, the same
  program, within 5° on the sky, not a BT16 star; of those, the 20 nearest in log10 of median S/N per pixel over
  5500–6500 Å (computed before any window statistic), required within a S/N ratio of 0.67–1.5 and |Δ RV| < 150 km/s
  (redrock redshift). Stars with < 10 qualifying controls, or median S/N < 5, are dropped and reported.
- Test: the FREEZE primary rank statistic and 100,000-draw permutation, one-sided. Because it is post-outcome and small,
  the threshold is p < 0.01 for "excess in DESI". Reported regardless: two-sided p, detections > 5.5, and a power check
  (each BT16 DESI spectrum × intrinsic 0.5% and 1% modulation, Gaussian LSF at R = 2000, conservative for DESI's
  R ≈ 2000–5500).

## A5 (2026-12-14, after the LAMOST outcome, before any SDSS repeat spectrum was opened): SDSS repeat epochs
A SkyServer crossmatch (`data/raw/other_surveys/sdss_dr17_specobjall_xmatch2arcsec.csv`) finds 90 further SDSS DR17
spectra of 57 BT16 stars, other than the spectrum BT16 used (other plates, or the same plate at another MJD). These have
noise independent of the spectrum the star was selected on, which makes them a test of persistence. Frozen now:
- Controls are taken from the same plate and MJD as each spectrum (same exposure, spectrograph and reduction): the
  K = 10 other spectra with class STAR and the same SDSS subclass (if fewer than 10, the adjacent subclasses of the same
  letter), not BT16 stars, nearest in snMedian, within a ratio of 0.67–1.5. Spectra with < 5 controls are dropped and
  reported. Spectra with zwarning != 0 are dropped.
- Primary A5 test: for each star, its repeat spectrum with the highest snMedian; FREEZE rank statistic with the
  100,000-draw permutation, one-sided; p < 0.01 → "the SDSS excess persists in an independent epoch".
- Reported regardless: the same statistic for the BT16 originals against same-plate controls built the same way (the
  selection-inflated baseline), the paired change original → repeat for the same stars, split by different-plate vs
  same-plate repeats, and detections above 5.0 and 5.5.
